# scripts/check_bad_coloring_containment.g
# 노트 3절 "일반 n (7)" (파): 한 유형의 정칙 D-색칠을 모두 열거해 |S| 와 "좋은 o* 가 있는가"를 적고, 좋은 o* 가 없는 색칠의 S 가
# 더 작은 S' 의 켤레를 포함하는지 센다(포함에 대해 극소인 나쁜 색칠이 있는가). Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. chi0 가 Ñ-정칙 D-색칠이고 S = Stab_Γ(chi0), 좋은 o* 는 Stab_S(o*) = K 인 K-궤도 o* 이다(scripts/check_atom_lemma.g 머리말).
#   "어느 닫힌 S 든 좋은 o* 가 있다"는 명제는 거짓이고(scripts/check_multi_marker.g) 유형 679 는 나쁜 chi0 를 가진다.
#   이 스크립트는 나쁜 chi0 의 S 가 다른 정칙 색칠의 S' (|S'| < |S|)의 Γ-켤레를 부분군으로 포함하는지 본다.
# 출력: 정칙 색칠마다 한 줄(chi, |S|/|K|, 좋은 o* 여부)과 나쁜 색칠마다 그것이 포함하는 작은 S' 의 켤레의 색칠과 좋은 o* 여부.
#
# 사용 (저장소 맨 위 폴더에서):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; TYPEIDX := 679; Read("scripts/check_bad_coloring_containment.g");' < /dev/null
# 한계: 정칙 색칠은 Tuples([1..D], k) 의 Ñ-궤도를 모두 훑어 구하므로 D^k 가 크면 쓸 수 없다. 포함 판정은 Γ 의 모든 켤레를 훑는다(작은 군에서만).
SizeScreen([220, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(DATAFILE) then Error("DATAFILE"); fi;
if not IsBound(TYPEIDX) then TYPEIDX := 679; fi;
Read(DATAFILE);
r := TYPEDATA[TYPEIDX + 1];
n := 2^r.m;
G := Group(List(r.gg, PermList));
if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
ksz := Size(K);
N := Normalizer(G, K);
orbs := Set(List(Orbits(K, [1..n]), Set));
k := Length(orbs);
Nt := Image(ActionHomomorphism(N, orbs, OnSets));
d := r.D;
Print("# 유형 ", r.i, " |K|=", ksz, " k=", k, " 궤도 크기 ", List(orbs, Length), " |Ñ|=", Size(Nt), " D=", d, " c=", r.c, "\n");
tuples := Orbits(Nt, Tuples([1..d], k), Permuted);
regs := List(Filtered(tuples, o -> Length(o) = Size(Nt)), o -> o[1]);
Ss := [];
for chi in regs do
  S := G;
  for cc in Set(chi) do
    idx := Filtered([1..k], j -> chi[j] = cc);
    S := Stabilizer(S, Set(Union(orbs{idx})), OnSets);
  od;
  good := false;
  for j in [1..k] do
    if Size(Stabilizer(S, orbs[j], OnSets)) = ksz then good := true; fi;
  od;
  Add(Ss, rec(chi := chi, S := S, good := good));
  Print("chi=", chi, " |S|/|K|=", Size(S) / ksz, " 좋은 o*=", good, "\n");
od;
for x in Ss do
  if not x.good then
    Print("나쁜 chi=", x.chi, " |S|=", Size(x.S), "\n");
    for y in Ss do
      if Size(y.S) < Size(x.S) then
        tr := RightTransversal(G, Normalizer(G, y.S));
        found := ForAny(tr, g -> IsSubgroup(x.S, y.S^g));
        if found then Print("    더 작은 S' 의 켤레를 포함한다: chi=", y.chi, " |S'|=", Size(y.S), " 좋은 o*=", y.good, "\n"); fi;
      fi;
    od;
  fi;
od;
QUIT;
