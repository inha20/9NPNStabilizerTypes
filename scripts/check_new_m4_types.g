# check_new_m4_types.g
# ====================
# 노트 3절 "일반 n (7)"의 m = 4 의 두 관찰을 군론으로 직접 확인한다(분할 자료를 쓰지 않는다).
#
# (가) c = 5 인 유형. A = GL(4,2), K = F_4-스칼라 omega 가 낳는 위수 3 인 군(F_2^4 \ 0 위에 고정점 없이 작용).
#      P = AGL(4,2), K-궤도의 크기는 [1,3,3,3,3,3], N_P(K) = GammaL(2,4)(위수 360), N_P(K)/K = S_5 가 다섯 개의 3-궤도 위에 자연스럽게 작용한다.
#      구별수 D = 5 이므로 c >= D = 5(노트의 "구별수와의 관계")이고, 5-색칠로 안정화군이 K 인 것이 있다. K-궤도 6개의 색칠을 전수로 훑어
#      c = 5 임을 정의 그대로(점 위 함수의 P-안정화군의 위수 = 3) 확인한다.
# (나) 이번에 lc 를 구한 K = 1, k = 16 인 세 유형(lc 14, 14, 15)의 장애물. 명제 H(b): K-궤도의 집합 O 의 부분집합 D 가 있어 N~ = P 에서 O \ D 를
#      점마다 고정하는 원소들이 D 위에서 정칙 부분집합(안정화군이 자명한 부분집합)을 갖지 않으면 lc <= |D| 이다.
#      (i)  A = GL(4,2): 두 점 {0, v} 를 점마다 고정하는 군이 나머지 14점 위에서 정칙 부분집합을 갖는가.
#      (ii) A = GL(4,2) 에서 벡터 e 를 고정하는 부분군(위수 1344, 비영벡터 위 궤도 [1,14]): 두 점 {0, e}, 나머지 14점.
#      (iii) A = 초평면을 보존하는 부분군(위수 1344, 비영벡터 위 궤도 [7,8]): 한 점 {0}, 나머지 15점.
#
# 사용: gap -q -o 3g scripts/check_new_m4_types.g < /dev/null   (GAP 4.12.1; 몇 초)
#
# 2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다.

SizeScreen([100000, 24]);

V := Elements(GF(2)^4);
zeroPos := Position(V, Zero(V[1]));
GLm := GL(4, 2);
AA := Action(GLm, V, OnRight);                    # GL(4,2) 를 V 의 16점 위의 순열군으로
trans := List(Basis(GF(2)^4), b -> PermList(List(V, v -> Position(V, v + b))));
if Size(AA) <> 20160 then Error("|GL(4,2)| 가 20160 이 아님"); fi;

# 부분군 A 로 P = V x| A (16점 위 순열군)을 만든다.
MakeP := function(A) return Group(Concatenation(GeneratorsOfGroup(A), trans)); end;

# 점 집합 S 위의 군 G 의 작용에서 안정화군이 자명한 부분집합(정칙 부분집합)이 있는가.
HasRegularSubset := function(G, S)
  local sets, orbs, o;
  sets := Combinations(S);
  orbs := OrbitsDomain(G, sets, OnSets);
  return ForAny(orbs, o -> Length(o) = Size(G));
end;

Print("# (가) c = 5 인 유형\n");
cl := Filtered(ConjugacyClasses(AA), c -> Order(Representative(c)) = 3 and Length(MovedPoints(Representative(c))) = 15);
Print("위수 3 이고 영벡터만 고정하는 원소의 켤레류: ", Length(cl), "개\n");
omega := Representative(cl[1]);
K := Group(omega);
P := MakeP(AA);
Print("|P| = ", Size(P), ", |K| = ", Size(K), "\n");
orbs := Set(List(Orbits(K, [1..16]), Set));
Print("K-궤도 크기: ", SortedList(List(orbs, Length)), "\n");
N := Normalizer(P, K);
Print("|N_P(K)| = ", Size(N), ", |N_P(K)/K| = ", Size(N) / Size(K), "\n");
act6 := Action(N, orbs, OnSets);
orbs3 := Filtered(orbs, o -> Length(o) = 3);
act5 := Action(N, orbs3, OnSets);
Print("N~ 가 K-궤도 6개에 하는 작용의 위수: ", Size(act6), " (충실하면 ", Size(N) / Size(K), ")\n");
Print("N~ 가 3-궤도 5개에 하는 작용: 위수 ", Size(act5), ", 대칭군 S_5 와 같다: ", Size(act5) = Factorial(5) and IsNaturalSymmetricGroup(act5) , "\n");

# 구별수: 6개 K-궤도의 색칠(c 색 이하) 가운데 N~ 안의 안정화군이 자명한 것이 있는 가장 작은 c
Dist := function(G, nPts, maxc)
  local c, chi, found, cols, S;
  for c in [1..maxc] do
    for chi in Tuples([0..c-1], nPts) do
      if Length(Set(chi)) < c then continue; fi;
      if Size(Stabilizer(G, chi, Permuted)) = 1 then
        return c;
      fi;
    od;
  od;
  return fail;
end;
Print("N~ 의 K-궤도 6개 위 작용의 구별수 D = ", Dist(act6, 6, 6), "\n");

# P 와 K 로 정의 그대로: g 가 K-궤도마다 상수이고 P-안정화군이 K 인 가장 작은 색의 수
StabOfColoring := function(P, orbs, chi)
  local ncol, S, col, cls;
  ncol := Maximum(chi) + 1;
  S := P;
  for col in [0..ncol-2] do
    cls := Union(orbs{Filtered([1..Length(orbs)], i -> chi[i] = col)});
    if Length(cls) > 0 then S := Stabilizer(S, cls, OnSets); fi;
  od;
  return S;
end;
cmin := fail; nTested := 0;
for c in [2..6] do
  found := false;
  for chi in Tuples([0..c-1], Length(orbs)) do
    if Length(Set(chi)) < c then continue; fi;
    nTested := nTested + 1;
    if Size(StabOfColoring(P, orbs, chi)) = Size(K) then found := true; break; fi;
  od;
  if found then cmin := c; break; fi;
od;
Print("정의대로 구한 c(A, K) = ", cmin, " (훑은 색칠 ", nTested, "개, c-1 색 이하는 모두 훑음)\n");

Print("\n# (나) K = 1, k = 16 인 세 유형의 장애물(명제 H(b))\n");
# P = V x| A 에서 점 집합 fixed 를 점마다 고정하는 군이 나머지 점 위에서 정칙 부분집합을 갖는가.
TestPointwise := function(label, A, fixed)
  local P1, Pf, rest, ok, f;
  P1 := MakeP(A);
  Pf := P1;
  for f in fixed do Pf := Stabilizer(Pf, f); od;
  rest := Difference([1..16], fixed);
  ok := HasRegularSubset(Pf, rest);
  Print(label, "점 ", Length(fixed), "개를 점마다 고정하는 군의 위수 ", Size(Pf), ", 나머지 ", Length(rest), "점 위에 정칙 부분집합이 있다: ", ok, "\n");
  return ok;
end;
# 비영벡터 위 A-궤도마다 대표를 하나씩 잡아 {0, v} 를 고정해 본다.
NonzeroOrbits := function(A)
  return Filtered(Orbits(A, [1..16]), o -> not (zeroPos in o));
end;

Print("(i) A = GL(4,2): P = AGL(4,2)\n");
for o in NonzeroOrbits(AA) do
  TestPointwise(Concatenation("    {0, v}, v 의 궤도 길이 ", String(Length(o)), ": "), AA, [zeroPos, o[1]]);
od;
Ae := Stabilizer(AA, Position(V, V[2]));
Print("(ii) A = GL(4,2)_e (비영벡터 위 궤도 크기 ", SortedList(List(NonzeroOrbits(Ae), Length)), ", |A| = ", Size(Ae), ")\n");
for o in NonzeroOrbits(Ae) do
  TestPointwise(Concatenation("    {0, v}, v 의 궤도 길이 ", String(Length(o)), ": "), Ae, [zeroPos, o[1]]);
od;
Hyp := Filtered([1..16], i -> V[i][1] = Zero(GF(2)));
Ah := Stabilizer(AA, Set(Hyp), OnSets);
Print("(iii) A = GL(4,2)_H (비영벡터 위 궤도 크기 ", SortedList(List(NonzeroOrbits(Ah), Length)), ", |A| = ", Size(Ah), ")\n");
TestPointwise("    {0}: ", Ah, [zeroPos]);
for o in NonzeroOrbits(Ah) do
  TestPointwise(Concatenation("    {0, v}, v 의 궤도 길이 ", String(Length(o)), ": "), Ah, [zeroPos, o[1]]);
od;
QUIT;
