# scripts/check_linear_b8_spread.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/search_linear_b6.g의 b = 8 실행(군 GL216 = GammaL(2,16))에서 "미정"(색칠 수 5^10이 한도를 넘음)으로 남은 류 하나를 구조로 푼다.
# 그 류: 닫힘의 위수 589824 = 2^16 * 9, 궤도 크기 3이 다섯과 48이 다섯, |N/H| = 14400.
# 구성: V = F_2^8, 행벡터 (a, b)(a, b는 F_2^4), U = {(a, 0)}. w4는 F_4의 생성원 omega가 F_2^4 = F_4^2에 곱으로 작용하는 행렬이다(2차 행렬 [[0,1],[1,1]]의 두 번 직합).
#   H는 (a, b) -> (a w4, b), (a, b) -> (a, b w4)와 (a, b) -> (a + b M, b)(M은 F_2 위의 임의의 4 x 4 행렬, 위수 2^16)가 만드는 군이다(위수 3 x 3 x 2^16).
#   H의 궤도는 U의 F_4-직선(U의 선 퍼짐; 점 3개씩) 다섯과 V/U의 F_4-직선 다섯의 원상(점 48개씩) 다섯이다.
# 점검: (1) H의 위수, 궤도 크기, 닫혔는지(모든 궤도를 제자리에 두는 원소들의 군의 위수 = |H|).
#   (2) N = N_G(H)(닫혔으므로 궤도 분할의 안정자군), |N/H|, N/H의 궤도 위 작용: 궤도 크기 5, 5(U 쪽과 V/U 쪽)이고 각 5점 위 작용의 상의 위수가 120, 120이며 곱이 |N/H|이다.
#   곧 N/H = S_5 x S_5가 5 + 5점에 독립으로 작용하므로 구별수는 D = 5이다(5점 위 S_5는 5색이 필요하고 5색이면 충분하다).
#   (3) 5색칠(U 쪽 점 다섯에 색 1..5를 하나씩, V/U 쪽 점 다섯에 색 1..5를 무작위 순열로 하나씩)의 G 안 안정자군의 위수가 |H|이면 c <= 5이고, c >= D = 5이므로 c = 5이다.
#   (4) PG(3,2)의 선 퍼짐(점 15개를 선 5개로 덮는 것)은 56개이고 GL(4,2)가 이행적으로 옮긴다(선 퍼짐은 모두 같다).
#   (5) GL216의 부분군 류 가운데 궤도 크기가 [3 x 5, 48 x 5]인 류를 모두 찾아 닫힘의 위수가 589824이고 궤도 분할이 같은 구조인지 본다: 3점 궤도의 합집합이 4차원 부분공간 U이고
#   3점 궤도가 각각 2차원 부분공간(0 포함)이고 48점 궤도가 U의 곁모듈들의 합집합이며 V/U로 사영한 상이 각각 2차원 부분공간(0 포함)이다. 이 구조이면 (4)에 의해 U 위의 퍼짐과 V/U 위의 퍼짐을
#   GL(U) x GL(V/U)(보완부분공간을 하나 잡아 GL(8,2)의 부분군으로 본다)로 구성한 H의 것으로 옮길 수 있으므로 궤도 분할이 GL(8,2)에서 같고, 닫힘은 궤도 분할이 정하므로 그 류의 닫힘은 H와 GL(8,2)에서 켤레이다.
#   (켤레를 원소로 찾아 확인하지는 않았다: 궤도 분할을 옮기는 원소를 라이브러리 RepresentativeAction으로 찾는 시도는 기억 한도에서 실패했다.)
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g scripts/check_linear_b8_spread.g < /dev/null
# 바꿀 값: NTRY(무작위로 고르는 5색칠의 수; 기본 6), RSEED(기본 5)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(NTRY) then NTRY := 6; fi;
if not IsBound(RSEED) then RSEED := 5; fi;
F := GF(2);
vecs := NormedRowVectors(F ^ 8);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(8, 2)), g -> Permutation(g, vecs, OnRight)));
Print("SPD G = GL(8,2), |G| = ", Size(G), ", 점 ", npts, "개\n");

# (1) H
w2 := [[0, 1], [1, 1]] * One(F);
w4 := DirectSumMat(w2, w2);
I4 := IdentityMat(4, F);
gensM := [DirectSumMat(w4, I4), DirectSumMat(I4, w4)];
for i in [1 .. 4] do
  for j in [1 .. 4] do
    m := IdentityMat(8, F);
    m[4 + i][j] := One(F);
    Add(gensM, m);
  od;
od;
H := Group(List(gensM, g -> Permutation(g, vecs, OnRight)));
orbs := List(Orbits(H, [1 .. npts]), Set);
st := G;
for o in orbs do
  if Size(st) > 1 and Length(o) < npts then st := Stabilizer(st, o, OnSets); fi;
od;
Print("SPD |H| = ", Size(H), ", 궤도 수 k = ", Length(orbs), ", 궤도 크기 = ", SortedList(List(orbs, Length)),
      ", 모든 궤도를 제자리에 두는 원소들의 군의 위수 = ", Size(st), ", 닫혔는가: ", Size(st) = Size(H), "\n");

# (2) N, N/H
N := Stabilizer(G, Set(orbs), OnSetsDisjointSets);
act := Action(N, orbs, OnSets);
Print("SPD |N| = ", Size(N), ", |N/H| = ", Size(N) / Size(H), ", 작용의 위수 = ", Size(act), ", 핵 = H: ", Size(N) / Size(act) = Size(H), "\n");
aorbs := Orbits(act, [1 .. Length(orbs)]);
imgs := List(aorbs, o -> Size(Action(act, o, OnPoints)));
Print("SPD N/H의 궤도 위 궤도 크기 = ", SortedList(List(aorbs, Length)), ", 각 궤도 위 작용의 상의 위수 = ", imgs, ", 곱 = ", Product(imgs),
      ", |N/H|와 같은가(곧 독립한 두 S_5): ", Product(imgs) = Size(act), "\n");

# (3) 5색칠
Uidx := Filtered([1 .. Length(orbs)], i -> Length(orbs[i]) = 3);
Widx := Filtered([1 .. Length(orbs)], i -> Length(orbs[i]) = 48);
Reset(GlobalMersenneTwister, RSEED);
sig := ();
cls5 := [];
nok := 0;
for t in [1 .. NTRY] do
  sig := Random(SymmetricGroup(5));
  cls5 := List([1 .. 5], c -> Union(orbs[Uidx[c]], orbs[Widx[c ^ sig]]));
  stc := G;
  for cc in cls5 do
    if Size(stc) > 1 then stc := Stabilizer(stc, cc, OnSets); fi;
  od;
  if Size(stc) = Size(H) then nok := nok + 1; fi;
  Print("SPD 5색칠 ", t, ": 순열 ", sig, ", G 안 안정자군의 위수 = ", Size(stc), ", = |H|: ", Size(stc) = Size(H), "\n");
od;
Print("SPD 5색칠 ", NTRY, "개 가운데 안정자군이 H인 것 ", nok, "개 -> c <= 5이고 D = 5이므로 c = 5(", nok = NTRY and Length(Uidx) = 5 and Length(Widx) = 5, ")\n");

# (4) PG(3,2)의 선 퍼짐
v4 := NormedRowVectors(F ^ 4);
lines4 := [];
for i in [1 .. 15] do
  for j in [i + 1 .. 15] do
    AddSet(lines4, Set([i, j, Position(v4, v4[i] + v4[j])]));
  od;
od;
spreads := [];
RecSpread := function(covered, chosen)
  local p, l;
  if Length(covered) = 15 then AddSet(spreads, Set(chosen)); return; fi;
  p := Difference([1 .. 15], covered)[1];
  for l in lines4 do
    if p in l and IsEmpty(Intersection(l, covered)) then RecSpread(Union(covered, l), Concatenation(chosen, [l])); fi;
  od;
end;
RecSpread([], []);
A4 := Group(List(GeneratorsOfGroup(GL(4, 2)), g -> Permutation(g, v4, OnRight)));
Print("SPD PG(3,2): 선 ", Length(lines4), "개, 선 퍼짐 ", Length(spreads), "개, GL(4,2)의 궤도 크기 ", Size(Orbit(A4, spreads[1], OnSetsSets)), ", 이행적: ", Size(Orbit(A4, spreads[1], OnSetsSets)) = Length(spreads), "\n");

# (5) GL216의 부분군 류
BlockDiag := function(a, b)
  local n, m, M, i, j;
  n := Length(a); m := Length(b);
  M := NullMat(n + m, n + m, F);
  for i in [1 .. n] do for j in [1 .. n] do M[i][j] := a[i][j]; od; od;
  for i in [1 .. m] do for j in [1 .. m] do M[n + i][n + j] := b[i][j]; od; od;
  return M;
end;
bas := Basis(GF(16));
fr := List(bas, x -> Coefficients(bas, x ^ 2));
gens := Concatenation(List(GeneratorsOfGroup(GL(2, 16)), g -> BlownUpMat(bas, g)), [BlockDiag(fr, fr)]);
M := Group(List(gens, m -> Permutation(m, vecs, OnRight)));
cls := ConjugacyClassesSubgroups(M);
Print("SPD GL216 = GammaL(2,16): |M| = ", Size(M), ", 궤도 ", SortedList(List(Orbits(M, [1 .. npts]), Length)), ", 부분군 류 ", Length(cls), "개\n");
want := SortedList(Concatenation(List([1 .. 5], i -> 3), List([1 .. 5], i -> 48)));
IsSubspaceSet := function(pts)
  return Size(Subspace(F ^ 8, List(pts, i -> vecs[i]))) = Length(pts) + 1;
end;
found := 0;
quot := fail;
for i in [1 .. Length(cls)] do
  L := Representative(cls[i]);
  orbsL := List(Orbits(L, [1 .. npts]), Set);
  if SortedList(List(orbsL, Length)) = want then
    found := found + 1;
    st := G;
    for o in orbsL do
      if Size(st) > 1 and Length(o) < npts then st := Stabilizer(st, o, OnSets); fi;
    od;
    small := Filtered(orbsL, o -> Length(o) = 3);
    big := Filtered(orbsL, o -> Length(o) = 48);
    Usub := Union(small);
    okU := Length(Usub) = 15 and IsSubspaceSet(Usub);
    okLines := ForAll(small, o -> IsSubspaceSet(o));
    okBig := true;
    for o in big do
      for j in o do
        for u in Usub do
          tt := vecs[j] + vecs[u];
          if not IsZero(tt) and not (Position(vecs, tt) in o) then okBig := false; fi;
        od;
      od;
    od;
    Uspace := Subspace(F ^ 8, List(Usub, j -> vecs[j]));
    quot := NaturalHomomorphismBySubspace(F ^ 8, Uspace);
    okQ := true;
    for o in big do
      qs := Set(List(o, j -> Image(quot, vecs[j])));
      if Length(qs) <> 3 or Size(Subspace(Range(quot), qs)) <> 4 then okQ := false; fi;
    od;
    Print("SPD GL216의 류 ", i, "(이 실행의 번호): |L| = ", Size(L), ", 닫힘의 위수 = ", Size(st), ", 3점 궤도의 합집합이 4차원 부분공간: ", okU,
          ", 3점 궤도가 각각 2차원 부분공간(0 포함): ", okLines, ", 48점 궤도가 U의 곁모듈의 합집합: ", okBig, ", V/U로의 상이 각각 2차원 부분공간(0 포함): ", okQ, "\n");
  fi;
od;
Print("SPD GL216의 부분군 류 가운데 궤도 크기가 [3 x 5, 48 x 5]인 류의 수 = ", found, "\n");
QUIT;
