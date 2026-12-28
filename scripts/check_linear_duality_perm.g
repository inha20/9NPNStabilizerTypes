# scripts/check_linear_duality_perm.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16): GL(LINB,2)의 점에서 닫힌 부분군 H마다 N = N_G(H)가 H-궤도 집합 위에 일으키는 치환군 A(H)(점 궤도 위)와
#   쌍대 군 tau(H) = {(g^-1)^T}에서 같은 방법으로 얻은 A(tau(H))(곧 H의 초평면 궤도 위; tau가 점과 초평면을 바꾼다)가 치환 동형인지(S_k 안에서 켤레인지) 가린다.
#   H가 점에서 닫혀 있으면 N 안에서 H-궤도를 모두 제자리에 두는 원소는 H뿐이므로 A(H)는 N/H와 같다(위수 |N/H|).
#   D_lin(H)(= A(H)의 구별수)가 쌍대에서 같은 것을 치환 동형이 설명하는지 보려는 것이다. 치환 동형이면 D_lin이 같고 그 거꾸로는 성립하지 않는다.
# 입력: LINB = 2, 3, 4이면 GL(LINB,2)의 부분군 켤레류를 모두 만든다(scripts/check_linear_closed.g와 같은 방법이라 번호가 같다).
#   LINB = 5이면 CLASSFILE(notes/linear_closed_classes_b5.g; CLASSGENS는 닫힌 류 210개의 점 순열 생성원 목록)을 읽는다. G 자신은 목록에 없고 자기쌍대이며 점 하나만 있어서 A가 자명하다.
# 출력: 닫힌 류마다 "DP b=.. 류=i |H|=.. k=.. |N/H|=.. A의 위수=.. A의 궤도 길이=[..] 쌍대의 A의 궤도 길이=[..] 순환 유형 분포 같음=참/거짓 2-부분집합 궤도 길이 모음 같음=참/거짓 A(H)와 A(쌍대)가 치환 동형=참/거짓"(위수가 다르면 "위수 다름"),
#   (A의 궤도 길이 = N/H가 H-궤도 k개 위에서 일으키는 궤도들의 길이 모음; 두 모음이 다르면 치환 동형이 아님이 곧바로 보인다. 2-부분집합 위의 궤도 길이 모음도 같은 구실의 증거이다.
#    순환 유형 분포는 A의 원소들이 k개 위에서 갖는 순환 유형의 분포(켤레류 크기로 센다)이고 쌍대와 같아야 한다: 노트 (16)의 손 증명에서 두 작용은 치환 지표가 같다),
#   끝에 "DP 요약". 번호는 scripts/check_linear_duality_clin.g의 DC 줄과 같다(같은 난수 시작값).
# 옵션: LINB(기본 4), CLASSFILE(LINB = 5에서 필요).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "LINB := 5; CLASSFILE := \"notes/linear_closed_classes_b5.g\";" scripts/check_linear_duality_perm.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
F := GF(2);
if not IsBound(LINB) then LINB := 4; fi;
Reset(GlobalMersenneTwister, 20261227);
vecs := NormedRowVectors(F^LINB);
npts := Length(vecs);
basis := IdentityMat(LINB, F);
G := Group(List(GeneratorsOfGroup(GL(LINB, 2)), g -> Permutation(g, vecs, OnRight)));
if IsBound(CLASSFILE) then
  Read(CLASSFILE);
  reps := List(CLASSGENS, gl -> Group(Concatenation([()], List(gl, l -> PermList(l)))));
else
  reps := List(ConjugacyClassesSubgroups(G), Representative);
fi;
IsPointClosed := function(H)
  local orbs, st, o;
  orbs := Set(List(Orbits(H, [1 .. npts]), Set));
  st := G;
  for o in orbs do
    if Size(st) > Size(H) then st := Stabilizer(st, o, OnSets); fi;
  od;
  return Size(st) = Size(H);
end;
MatOf := function(g)
  return List(basis, e -> vecs[Position(vecs, e)^g]);
end;
DualOf := function(S)
  return Group(List(GeneratorsOfGroup(S), g -> Permutation(TransposedMat(MatOf(g)^-1), vecs, OnRight)), ());
end;
# H-궤도 집합 위의 N_G(H)의 치환군(차수 k)
OrbitAction := function(H)
  local orbs, N, hom;
  orbs := Set(List(Orbits(H, [1 .. npts]), Set));
  N := Normalizer(G, H);
  hom := ActionHomomorphism(N, orbs, OnSets);
  return [Image(hom), Size(N), Length(orbs)];
end;
closedIdx := Filtered([1 .. Length(reps)], i -> IsPointClosed(reps[i]));
nyes := 0; nno := 0; nsize := 0; nnontriv := 0; nodiff := 0; nnoorb := 0; nno2 := 0; nctdiff := 0;
CycDist := function(A, k)
  return Collected(List(ConjugacyClasses(A), c -> [Size(c), SortedList(CycleLengths(Representative(c), [1 .. k]))]));
end;
PairOrbs := function(A, k)
  return SortedList(List(Orbits(A, Combinations([1 .. k], 2), OnSets), Length));
end;
for i in closedIdx do
  r1 := OrbitAction(reps[i]);
  r2 := OrbitAction(DualOf(reps[i]));
  k := r1[3];
  if r1[3] <> r2[3] then Error("궤도 수가 다르다"); fi;
  if Size(r1[1]) <> r1[2] / Size(reps[i]) then Error("A(H)의 위수가 |N/H|와 다르다(점에서 닫히지 않았다?)"); fi;
  if Size(r1[1]) > 1 then nnontriv := nnontriv + 1; fi;
  o1 := SortedList(List(Orbits(r1[1], [1 .. k]), Length));
  o2 := SortedList(List(Orbits(r2[1], [1 .. k]), Length));
  if o1 <> o2 then nodiff := nodiff + 1; fi;
  ctsame := CycDist(r1[1], k) = CycDist(r2[1], k);
  if not ctsame then nctdiff := nctdiff + 1; fi;
  p2same := PairOrbs(r1[1], k) = PairOrbs(r2[1], k);
  if Size(r1[1]) <> Size(r2[1]) then
    res := "위수 다름"; nsize := nsize + 1;
  elif k = 1 or Size(r1[1]) = 1 then
    res := "참"; nyes := nyes + 1;
  elif IsConjugate(SymmetricGroup(k), r1[1], r2[1]) then
    res := "참"; nyes := nyes + 1;
  else
    res := "거짓"; nno := nno + 1;
    if o1 <> o2 then nnoorb := nnoorb + 1; fi;
    if o1 <> o2 or not p2same then nno2 := nno2 + 1; fi;
  fi;
  Print("DP b=", LINB, " 류=", i, " |H|=", Size(reps[i]), " k=", k, " |N/H|=", r1[2] / Size(reps[i]), " A의 위수=", Size(r1[1]), " A의 궤도 길이=", o1, " 쌍대의 A의 궤도 길이=", o2, " 순환 유형 분포 같음=", ctsame, " 2-부분집합 궤도 길이 모음 같음=", p2same, " A(H)와 A(쌍대)가 치환 동형=", res, "\n");
od;
Print("DP 요약 b=", LINB, ": 닫힌 류 ", Length(closedIdx), "개(G 자신 ", Number(closedIdx, i -> Size(reps[i]) = Size(G)), "개 포함), N/H가 자명하지 않은 류 ", nnontriv, "개, 치환 동형 ", nyes, "개, 치환 동형 아님 ", nno, "개(그 가운데 N/H의 궤도 길이 모음이 달라서 곧바로 알 수 있는 것 ", nnoorb, "개, 궤도 길이 모음이나 2-부분집합 위의 궤도 길이 모음이 달라서 알 수 있는 것 ", nno2, "개), 위수 다름 ", nsize, "개, N/H의 궤도 길이 모음이 H와 쌍대에서 다른 류 ", nodiff, "개, 원소들의 순환 유형 분포(순환 유형별 원소 수)가 H와 쌍대에서 다른 류 ", nctdiff, "개\n");
QUIT_GAP(0);
