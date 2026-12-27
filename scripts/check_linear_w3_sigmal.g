# (Claude가 쓴 코드이고 저자 검토 전이다) 노트 3절 (23)의 (13): H = SigmaL(2,4) (x) GL(3,2) <= GL(12,2)를 처음부터 만들어
# 궤도, 닫힘, 궤도의 F_4 행렬식 표지, 합집합 U2 = (크기 105 궤도) 합 (크기 420 궤도)의 T = GL(4,2) (x) GL(3,2) 안 안정자군을 센다.
# X = F_4^2 = F_2^4(좌표 (a1, b1, a2, b2) = (a1 + b1 w, a2 + b2 w)), W = F_2^3, V = X (x) W의 점 4095개.
# 닫힘과 안정자군은 보조정리 TS′(Seg의 안정자군이 T)로 T 안에서 구한 것이다. G 안의 안정자군은 scripts/check_linear_w3_petersen.py의 배치 논증으로 정한다.
# 끝의 "SIG2" 줄은 SL(2,4), SigmaL(2,4), GL(2,4), GammaL(2,4), Sp(4,2)의 같은 점검이다(표의 류를 가리는 데 쓴다).
# 실행(저장소 맨 위 폴더): gap -q -o 3g scripts/check_linear_w3_sigmal.g < /dev/null (몇 초)
SizeScreen([200, 24]);
F := GF(2);
q4 := GF(4);
w := Z(4);
bas4 := Basis(q4, [One(q4), w]);
ToF2 := function(M)   # F_4 위 2x2 행렬 M -> F_2 위 4x4 행렬(행벡터에 오른쪽에서 곱한다)
  local R, i, e, vec, img;
  R := [];
  for i in [1 .. 2] do
    for e in [One(q4), w] do
      vec := ListWithIdenticalEntries(2, Zero(q4));
      vec[i] := e;
      img := vec * M;
      Add(R, Concatenation(List(img, x -> Coefficients(bas4, x))));
    od;
  od;
  return List(R, r -> List(r, x -> IntFFE(x) * One(F)));
end;
Frob := function()   # (x1, x2) -> (x1^2, x2^2)
  local R, i, e, vec, img;
  R := [];
  for i in [1 .. 2] do
    for e in [One(q4), w] do
      vec := ListWithIdenticalEntries(2, Zero(q4)); vec[i] := e;
      img := List(vec, x -> x ^ 2);
      Add(R, Concatenation(List(img, x -> Coefficients(bas4, x))));
    od;
  od;
  return List(R, r -> List(r, x -> IntFFE(x) * One(F)));
end;
Y := Group(Concatenation(List(GeneratorsOfGroup(SL(2, 4)), ToF2), [Frob()]));
Print("SIG |Y| = ", Size(Y), " (SigmaL(2,4)의 위수는 120)\n");
vecs := NormedRowVectors(F ^ 12);
npts := Length(vecs);
Kr := KroneckerProduct;
IY := IdentityMat(4, F); IZ := IdentityMat(3, F);
zg := GeneratorsOfGroup(GL(3, 2));
mk := m -> Permutation(m, vecs, OnRight);
H := Group(Concatenation(List(GeneratorsOfGroup(Y), y -> mk(Kr(y, IZ))), List(zg, z -> mk(Kr(IY, z)))));
TT := Group(Concatenation(List(GeneratorsOfGroup(GL(4, 2)), a -> mk(Kr(a, IZ))), List(zg, z -> mk(Kr(IY, z)))));
Print("SIG |H| = ", Size(H), " (120 * 168 = 20160), |T| = ", Size(TT), "\n");
orbs := SortedList(List(Orbits(H, [1 .. npts]), Set));
Print("SIG H의 궤도 크기 = ", SortedList(List(orbs, Length)), "\n");
st := TT;
for c in orbs do st := Stabilizer(st, c, OnSets); od;
Print("SIG 닫힘의 위수 = ", Size(st), " (T 안; 보조정리 TS′에 의해 G 안의 닫힘과 같다)\n");
# 궤도마다 텐서의 상(세 열 벡터가 펼치는 X의 부분공간)과 F_4 행렬식의 값 집합
ToF4 := function(c)   # X의 좌표 (a1,b1,a2,b2) -> F_4^2
  return [IntFFE(c[1]) * One(q4) + IntFFE(c[2]) * w, IntFFE(c[3]) * One(q4) + IntFFE(c[4]) * w];
end;
Det4 := function(x, y) return x[1] * y[2] - x[2] * y[1]; end;
v := 0; cols := [];
for o in orbs do
  dets := [];
  dims := [];
  for p in o do
    v := vecs[p];
    cols := List([1 .. 3], j -> List([1 .. 4], i -> v[(i - 1) * 3 + j]));
    dims := Union(dims, [RankMat(cols)]);
    if RankMat(cols) = 2 then
      # 서로 독립인 두 열을 골라 F_4 행렬식을 센다
      pr := First(Combinations([1 .. 3], 2), s -> RankMat(cols{s}) = 2);
      dets := Union(dets, [Det4(ToF4(cols[pr[1]]), ToF4(cols[pr[2]]))]);
    fi;
  od;
  Print("SIG 궤도 크기 ", Length(o), ": 텐서 계수 ", dims, ", 계수 2일 때 F_4 행렬식 값 ", dets, "\n");
od;
big := Filtered(orbs, o -> Length(o) = 105 or Length(o) = 420);
U2 := Union(big);
Print("SIG U2 = 크기 105, 420 궤도의 합집합, |U2| = ", Length(U2), "\n");
sU := Stabilizer(TT, U2, OnSets);
Print("SIG Stab_T(U2)의 위수 = ", Size(sU), " (H와 같으면 20160)\n");
# 노트 (13)의 표에서 위수 60, 120, 180, 360, 720인 Y를 SL(2,4), SigmaL(2,4), GL(2,4), GammaL(2,4), Sp(4,2)로 가리는 점검: 같은 방법으로 H = Y (x) GL(3,2)의 궤도 크기와 닫힘의 위수를 센다.
Report := function(name, gens4)
  local Yg, Hg, orbs2, st2, c2;
  Yg := Group(gens4);
  Hg := Group(Concatenation(List(GeneratorsOfGroup(Yg), y -> mk(Kr(y, IZ))), List(zg, z -> mk(Kr(IY, z)))));
  orbs2 := SortedList(List(Orbits(Hg, [1 .. npts]), Set));
  st2 := TT;
  for c2 in orbs2 do st2 := Stabilizer(st2, c2, OnSets); od;
  Print("SIG2 ", name, ": |Y| = ", Size(Yg), ", |H| = ", Size(Hg), ", H의 궤도 크기 = ", SortedList(List(orbs2, Length)), ", 닫힘의 위수 = ", Size(st2), "\n");
end;
gl24 := List(GeneratorsOfGroup(GL(2, 4)), ToF2);
Report("SL(2,4)", List(GeneratorsOfGroup(SL(2, 4)), ToF2));
Report("SigmaL(2,4)", Concatenation(List(GeneratorsOfGroup(SL(2, 4)), ToF2), [Frob()]));
Report("GL(2,4)", gl24);
Report("GammaL(2,4)", Concatenation(gl24, [Frob()]));
Report("Sp(4,2)", GeneratorsOfGroup(Sp(4, 2)));
QUIT;
