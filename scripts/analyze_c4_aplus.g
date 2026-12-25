# scripts/analyze_c4_aplus.g
# A⊕I 표본(m = 5)에서 c = 4 인 네 유형의 K 가 AGL(5,2) 안에서 서로 켤레인지, K 의 군 종류가 같은지 본다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 읽는 것: scripts/dump_to_gap_data.py 로 만든 m = 5 자료(DATAFILE). D >= DMIN 인 유형을 모두 모은다(기본 DMIN := 4).
# 한다:
#   (1) 평행이동군 V := 점 i <-> 벡터 i-1 (2진수) 에서 i -> ((i-1) XOR v) + 1 들이 낳는 군; V 가 모든 Gamma 에 들어 있는지 단언한다.
#   (2) AGL := V 의 대칭군 Sym(2^m) 안의 정규화군 (= AGL(m, 2)) 으로 놓고, K 의 위수·군 종류(IdGroup)와 K-궤도 크기를 적는다.
#   (3) 유형 쌍마다 K_i 와 K_j 가 AGL 안에서 켤레인지 IsConjugate 로 본다 (Gamma_i, Gamma_j 는 서로 다른 군이라도 K 는 AGL 의 부분군이다).
# 사용: gap -q -o 3g -c 'DATAFILE := "파일.g"; Read("scripts/analyze_c4_aplus.g"); QUIT;' < /dev/null
# 한계: IsConjugate 는 GAP 의 되돌이 탐색이라 시간이 걸릴 수 있다. 켤레가 아니라는 답과 맞다는 답 모두 GAP 의 계산이며 손 증명이 없다.

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(DMIN) then DMIN := 4; fi;
Read(DATAFILE);

sel := Filtered(TYPEDATA, r -> r.D >= DMIN);
Print("# D >= ", DMIN, " 인 유형 ", Length(sel), "개\n");
if Length(sel) = 0 then Error("D >= DMIN 인 유형이 없다"); fi;
m := sel[1].m;
n := 2^m;
Gs := List(sel, r -> Group(List(r.gg, PermList)));
Ks := List(sel, r -> Subgroup(Gs[Position(sel, r)], List(r.kg, PermList)));
# (1) 평행이동군 V: 점 i 는 벡터 i-1 (2진수)이고 평행이동 v 는 i -> ((i-1) XOR v) + 1 이다(덤프의 번호 붙임; m = 2 의 생성원으로 확인한 규칙).
#     V 가 모든 Gamma 에 들어 있는지 단언한다.
Xor2 := function(a, b)
  local r, p;
  r := 0; p := 1;
  while a > 0 or b > 0 do
    if (a mod 2) <> (b mod 2) then r := r + p; fi;
    a := QuoInt(a, 2); b := QuoInt(b, 2); p := p * 2;
  od;
  return r;
end;
xorperm := function(v) return PermList(List([1..n], i -> Xor2(i - 1, v) + 1)); end;
V := Group(List([0..m-1], j -> xorperm(2^j)));
if Size(V) <> n then Error("V 의 위수가 2^m 이 아니다"); fi;
for j in [1..Length(sel)] do
  if not IsSubgroup(Gs[j], V) then Error("V 가 Gamma 의 부분군이 아니다: j=", j); fi;
od;
t1 := Runtime();
AGLm := Normalizer(SymmetricGroup(n), V);
Print("# AGL(", m, ",2) := N_Sym(", n, ")(V), 위수 ", Size(AGLm), " (", Int((Runtime() - t1) / 1000), "초)\n");
for j in [1..Length(sel)] do
  if not IsSubgroup(AGLm, Gs[j]) then Error("Gamma 가 AGL 의 부분군이 아니다: j=", j); fi;
  Print("K", j, ": i=", sel[j].i, " |A|=", sel[j].A, " |K|=", Size(Ks[j]), " IdGroup=", IdGroup(Ks[j]),
        " K-궤도 크기 ", SortedList(List(Orbits(Ks[j], [1..n]), Length)), " D=", sel[j].D, " c=", sel[j].c, "\n");
od;
for a in [1..Length(sel)] do
  for b in [a+1..Length(sel)] do
    if Size(Ks[a]) <> Size(Ks[b]) then continue; fi;
    t1 := Runtime();
    conj := IsConjugate(AGLm, Ks[a], Ks[b]);
    Print("K", a, " ~ K", b, " (AGL 안): ", conj, " (", Int((Runtime() - t1) / 1000), "초)\n");
  od;
od;
