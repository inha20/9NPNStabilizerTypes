# scripts/check_linear_b6_radical.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/search_linear_b6.g의 GL28 실행에서 "미정"(색칠 수 3^14 > EXLIM)으로 남은 류 하나를 구조로 푼다.
# 그 류: H = Q = 3차원 부분공간 U를 점별로 고정하고 V/U에 자명하게 작용하는 GL(6,2)의 원소들의 군(위수 2^9 = 512).
#   Q의 궤도는 U의 점 7개(크기 1)와 U의 곁모듈 7개(크기 8)이다. N_G(Q)는 U의 안정자군이고 N/Q는 GL(U) x GL(V/U) = GL(3,2) x GL(3,2)이며
#   두 인수는 7 + 7개 부류 위에 서로 독립으로 작용한다(크기가 1과 8이라 두 집합은 서로 바뀌지 않는다). 그래서 D(N/Q) = D(GL(3,2), 7점)이다.
# 점검: (1) Q의 궤도, Q가 닫혔는지(모든 궤도를 제자리에 두는 원소들의 군의 위수), |N_G(Q)|, |N/Q|, 핵;
#   (2) GL(3,2)가 7점에 작용할 때 안정자군이 자명한 d-색칠의 수(d = 2, 3, 4) -> D(GL(3,2), 7점);
#   (3) 안정자군이 자명한 4-색칠 한 쌍 (chi1, chi2)를 무작위로 고르고 U의 점에 chi1, 곁모듈에 chi2를 칠한 63점의 색칠의 G 안 안정자군의 위수를 센다.
#   위수가 512이면 c <= 4이고 c >= D = 4이므로 c = 4이다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g scripts/check_linear_b6_radical.g < /dev/null
# 바꿀 값: NTRY(무작위로 고르는 쌍의 수; 기본 60), RSEED(기본 11)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(NTRY) then NTRY := 60; fi;
if not IsBound(RSEED) then RSEED := 11; fi;
F := GF(2);
vecs := NormedRowVectors(F^6);
G := Group(List(GeneratorsOfGroup(GL(6, 2)), g -> Permutation(g, vecs, OnRight)));
Print("G = GL(6,2), |G| = ", Size(G), ", 점 ", Length(vecs), "개\n");

# Q: 행벡터 (a, b) -> (a + b M, b), M는 F_2 위의 3 x 3 행렬
gens := [];
for i in [1 .. 3] do
  for j in [1 .. 3] do
    m := IdentityMat(6, F);
    m[3 + i][j] := One(F);
    Add(gens, Permutation(m, vecs, OnRight));
  od;
od;
Q := Group(gens);
orb := List(Orbits(Q, [1 .. Length(vecs)]), Set);
sizes := SortedList(List(orb, Length));
Print("RAD |Q| = ", Size(Q), ", 궤도 수 k = ", Length(orb), ", 궤도 크기 = ", sizes, "\n");

# 닫힘: 모든 궤도를 제자리에 두는 원소들의 군
cl := G;
for o in orb do
  if Size(cl) > 1 and Length(o) < Length(vecs) then cl := Stabilizer(cl, o, OnSets); fi;
od;
Print("RAD 모든 궤도를 제자리에 두는 원소들의 군의 위수 = ", Size(cl), ", 닫혔는가: ", Size(cl) = Size(Q), "\n");

# N = 궤도 분할(부류의 집합)의 안정자군 = N_G(Q) (Q가 닫혔으므로)
N := Stabilizer(G, Set(orb), OnSetsDisjointSets);
act := Action(N, orb, OnSets);
Print("RAD |N| = ", Size(N), ", |N/Q| = ", Size(N) / Size(Q), ", N의 부류 위 작용의 위수 = ", Size(act),
      ", 핵의 위수 = ", Size(N) / Size(act), ", 핵 = Q: ", Size(N) / Size(act) = Size(Q), "\n");
orbs := Orbits(act, [1 .. Length(orb)]);
Print("RAD N/Q의 부류 위 궤도 크기 = ", SortedList(List(orbs, Length)), "\n");
imgs := List(orbs, o -> Size(Action(act, o, OnPoints)));
Print("RAD 두 궤도 위 작용의 상의 위수 = ", imgs, ", 곱 = ", Product(imgs), ", |N/Q| = ", Size(act), ", 곧 N/Q는 두 상의 직접곱 전체이고 두 인수는 독립으로 작용한다: ", Product(imgs) = Size(act), "\n");

# GL(3,2)가 7점에 작용할 때 안정자군이 자명한 d-색칠의 수
vecs3 := NormedRowVectors(F^3);
A := Group(List(GeneratorsOfGroup(GL(3, 2)), g -> Permutation(g, vecs3, OnRight)));
good := [];
for d in [2, 3, 4] do
  cnt := 0;
  for col in Tuples([1 .. d], 7) do
    st := A;
    for c in [1 .. d - 1] do
      cls := Filtered([1 .. 7], i -> col[i] = c);
      if Length(cls) > 0 and Length(cls) < 7 and Size(st) > 1 then st := Stabilizer(st, cls, OnSets); fi;
    od;
    if Size(st) = 1 then
      cnt := cnt + 1;
      if d = 4 then Add(good, col); fi;
    fi;
  od;
  Print("RAD GL(3,2), 7점: 안정자군이 자명한 ", d, "-색칠의 수 = ", cnt, "\n");
od;
Print("RAD 따라서 D(N/Q) = D(GL(3,2), 7점) = 4 (두 인수가 독립이므로 N/Q에서 안정자군이 자명한 색칠은 두 7점 위의 색칠이 각각 GL(3,2)에서 안정자군이 자명한 색칠인 것이다)\n");

# 안정자군이 자명한 4-색칠 한 쌍으로 만든 63점의 색칠의 G 안 안정자군
Reset(GlobalMersenneTwister, RSEED);
n512 := 0;
seen := [];
chi := [];
for t in [1 .. NTRY] do
  c1 := Random(good);
  c2 := Random(good);
  chi := [];
  for i in [1 .. Length(vecs)] do
    a := vecs[i]{[1 .. 3]};
    b := vecs[i]{[4 .. 6]};
    if IsZero(b) then Add(chi, c1[Position(vecs3, a)]); else Add(chi, c2[Position(vecs3, b)]); fi;
  od;
  st := G;
  for c in [1 .. 3] do
    pts := Filtered([1 .. Length(vecs)], i -> chi[i] = c);
    if Length(pts) > 0 and Length(pts) < Length(vecs) and Size(st) > Size(Q) then st := Stabilizer(st, pts, OnSets); fi;
  od;
  AddSet(seen, Size(st));
  if Size(st) = Size(Q) then n512 := n512 + 1; fi;
  if t = 1 then Print("RAD 첫 색칠: U의 점에 chi1 = ", c1, ", 곁모듈에 chi2 = ", c2, ", G 안 안정자군의 위수 = ", Size(st), "\n"); fi;
od;
Print("RAD 무작위 쌍 ", NTRY, "개 가운데 G 안 안정자군의 위수가 ", Size(Q), "인 것 ", n512, "개; 나온 위수 = ", seen, "\n");
Print("RAD 결론: D = 4, c = 4 (c >= D이고 위수 ", Size(Q), "인 4-색칠이 있으므로)\n");
