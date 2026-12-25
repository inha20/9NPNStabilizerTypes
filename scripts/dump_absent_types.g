# dump_absent_types.g
# ===================
# 닫혔지만 안 나타나는 유형 (A, K) 마다 Gamma = V x| A 의 생성원과 K 의 생성원을 점 위 순열(1..2^m)로 덤프한다.
# scripts/compare_c_distinguishing.py 가 이 덤프만으로 (GAP 없이) 다음을 다시 계산한다:
#   - K-궤도의 집합 O 와 정규화군 몫 N~ = N_Gamma(K)/K 의 O 위 작용,
#   - 필요한 값의 수 c(A, K)  (명제 I; Gamma 의 모든 원소 gamma 가 거는 조건을 쓴다),
#   - N~ 의 구별수 D(N~, O)   (N_Gamma(K) 의 원소가 거는 조건만 쓴다).
# 유형을 나열하는 부분은 scripts/type_driven_absent.g(GroupsOfM, OrbSets, ClosedInGroup, CoverAbsent)와
# scripts/analyze_two_group_absent.g(KListOfA)를 그대로 쓴다. 닫힘과 안 나타남은 거기서 판정한 것이다(여기서 새로 판정하지 않는다).
#
# 실행 (저장소 맨 위 폴더에서; 두 파일을 먼저 읽는다. SmallGroups 가 필요하다):
#   gap -q -o 4g -c 'Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); Read("scripts/dump_absent_types.g"); DumpAbsentTypes(3, "all"); QUIT;' < /dev/null
#   m = 4 는 오래 걸려(CPU 시간 40분쯤) 류를 |A| 로 둘로 나눠 코어 둘에서 돌린다(류 번호는 세션마다 바뀔 수 있어 번호가 아니라 위수로 나눈다):
#     DumpAbsentTypes(4, A -> Size(A) <= 64);   DumpAbsentTypes(4, A -> Size(A) > 64);
#
# 출력 (한 줄 = 안 나타나는 유형 하나, 공백으로 나눔; 대괄호 안은 GAP 목록):
#   T m ci |A| kk |K| k [K-궤도 크기] |N_Gamma(K)| [A 의 0 아닌 벡터 위 궤도 크기] [Gamma 의 생성원들] [K 의 생성원들]
#     생성원 = 점 1..2^m 위의 순열을 상(image) 목록으로 쓴 것(ListPerm). 점 1 = 영벡터.
#     ci = GL(m,2) 의 부분군 류 번호, kk = Gamma-켤레류 번호(둘 다 세션마다 바뀔 수 있어 표시용).
#   TOTAL m 개수 = 이 호출이 낸 유형의 수.
# m = 5 의 표본(2026-12-25): 닫힌 A 하나를 직접 주고 같은 줄을 낸다. DumpAbsentTypesOfA(m, A, ci) 는 닫힌 A 하나, SampleA(m, 이름) 은 이름("S5", "S6", "L2xL3",
#   "L3x1", "L3S2", "L4x1")으로 정한 행렬군, SampleAMu(m, 정수 목록) 은 열의 중복도 mu 로 정한 A_mu 이다(아래 정의). m = 5 는 닫힌 A 가 많아 전수하지 않았고
#   표본 몇 개만 돌렸다(노트 3절 "일반 n (7)"의 "m = 5 의 표본").
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

SizeScreen([100000, 24]);

DumpAbsentTypes := function(m, selector)
  local n2, G, P, V, ccP, ci, A, orbsA, S, O, Gamma, Ks, kk, K, orbsK, isAbs, nAbs, sizesA;
  n2 := 2^m;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  Reset(GlobalMersenneTwister, 1);
  ccP := ConjugacyClassesSubgroups(P);
  nAbs := 0;
  for ci in [1..Length(ccP)] do
    A := Representative(ccP[ci]);
    if selector <> "all" and not selector(A) then continue; fi;
    orbsA := List(Orbits(A, [2..n2]), Set);
    S := P;
    for O in orbsA do S := Stabilizer(S, O, OnSets); od;
    if Size(S) <> Size(A) then continue; fi;       # 닫히지 않은 A 는 건너뛴다
    sizesA := SortedList(List(orbsA, Length));
    Gamma := ClosureGroup(V, A);
    if Size(Gamma) <> n2 * Size(A) then Error("Gamma 의 위수"); fi;
    Ks := KListOfA(n2, Gamma, V, A);
    for kk in [1..Length(Ks)] do
      K := Ks[kk];
      orbsK := OrbSets(K, n2);
      if not ClosedInGroup(Gamma, K, orbsK) then continue; fi;
      isAbs := CoverAbsent(Gamma, K, orbsK, n2);
      if isAbs = fail then Error("CoverAbsent 가 미정: ci=", ci, " kk=", kk); fi;
      if not isAbs then continue; fi;
      nAbs := nAbs + 1;
      Print("T ", m, " ", ci, " ", Size(A), " ", kk, " ", Size(K), " ", Length(orbsK), " ",
            SortedList(List(orbsK, Length)), " ", Size(Normalizer(Gamma, K)), " ", sizesA, " ",
            List(GeneratorsOfGroup(Gamma), g -> ListPerm(g, n2)), " ",
            List(GeneratorsOfGroup(K), g -> ListPerm(g, n2)), "\n");
    od;
  od;
  Print("TOTAL ", m, " ", nAbs, "\n");
end;

# 주어진 닫힌 A (GroupsOfM(m).P 의 부분군; 행렬로 만든다) 하나에 대해 같은 줄을 낸다. m = 5 의 표본에 쓴다.
# 닫히지 않은 A 는 "# A 가 닫히지 않음" 을 내고 fail 을 돌려준다. 줄 끝에 "TOTAL m 개수" 를 낸다.
#   gap -q -o 4g -c 'Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); Read("scripts/dump_absent_types.g"); DumpAbsentTypesOfA(5, SampleA(5, "S5"), 1); QUIT;' < /dev/null
DumpAbsentTypesOfA := function(m, A, ci)
  local n2, G, P, V, orbsA, S, O, Gamma, Ks, kk, K, orbsK, isAbs, nAbs, sizesA, nK, nClosed;
  n2 := 2^m;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  if not IsSubgroup(P, A) then Error("A 가 GL(m,2) 의 부분군이 아님"); fi;
  Reset(GlobalMersenneTwister, 1);
  orbsA := List(Orbits(A, [2..n2]), Set);
  S := P;
  for O in orbsA do S := Stabilizer(S, O, OnSets); od;
  sizesA := SortedList(List(orbsA, Length));
  if Size(S) <> Size(A) then Print("# A 가 닫히지 않음 |A|=", Size(A), " 안정화군 ", Size(S), "\n"); return fail; fi;
  Gamma := ClosureGroup(V, A);
  if Size(Gamma) <> n2 * Size(A) then Error("Gamma 의 위수"); fi;
  Print("# A ci=", ci, " |A|=", Size(A), " 궤도 크기 ", sizesA, "\n");
  Ks := KListOfA(n2, Gamma, V, A);
  Print("# K 류 ", Length(Ks), "개\n");
  nAbs := 0; nClosed := 0;
  for kk in [1..Length(Ks)] do
    K := Ks[kk];
    orbsK := OrbSets(K, n2);
    if not ClosedInGroup(Gamma, K, orbsK) then continue; fi;
    nClosed := nClosed + 1;
    isAbs := CoverAbsent(Gamma, K, orbsK, n2);
    if isAbs = fail then Error("CoverAbsent 가 미정: ci=", ci, " kk=", kk); fi;
    if not isAbs then continue; fi;
    nAbs := nAbs + 1;
    Print("T ", m, " ", ci, " ", Size(A), " ", kk, " ", Size(K), " ", Length(orbsK), " ",
          SortedList(List(orbsK, Length)), " ", Size(Normalizer(Gamma, K)), " ", sizesA, " ",
          List(GeneratorsOfGroup(Gamma), g -> ListPerm(g, n2)), " ",
          List(GeneratorsOfGroup(K), g -> ListPerm(g, n2)), "\n");
  od;
  Print("# 닫힌 K ", nClosed, "개, 안 나타나는 K ", nAbs, "개\n");
  Print("TOTAL ", m, " ", nAbs, "\n");
  return nAbs;
end;

# m = 5 의 표본 A (행렬군). 이름: "S5" (좌표 순열), "S6" (F_2^6 의 짝수 무게 부분공간 위의 S_6), "L2xL3" (GL(2,2) x GL(3,2) 블록 대각),
# "L3x1" (GL(3,2) 가 앞 세 좌표에만 작용), "L3S2" (GL(3,2) 와 뒤 두 좌표의 맞바꿈), "L4x1" (GL(4,2) 가 앞 네 좌표에만 작용).
SampleA := function(m, name)
  local G, mats, sh, sigma, mk, g, M, B, i, j, perms, L2, L3, L4, v;
  G := GroupsOfM(m);
  mats := [];
  if name = "S5" then
    for g in [(1,2), (1,2,3,4,5)] do Add(mats, PermutationMat(g, 5, GF(2))); od;
  elif name = "S6" then
    # 짝수 무게 부분공간의 기저 b_i = e_i + e_6 (i = 1..5). 좌표 (w_1..w_5)가 w 를 정한다.
    for g in [(1,2), (1,2,3,4,5,6)] do
      M := [];
      for i in [1..5] do
        v := ListWithIdenticalEntries(6, Zero(GF(2)));
        v[i^g] := v[i^g] + One(GF(2));
        v[6^g] := v[6^g] + One(GF(2));
        Add(M, v{[1..5]});
      od;
      Add(mats, M);
    od;
  elif name = "L2xL3" then
    for g in GeneratorsOfGroup(GL(2, 2)) do
      M := IdentityMat(5, GF(2)); M{[1..2]}{[1..2]} := g; Add(mats, M);
    od;
    for g in GeneratorsOfGroup(GL(3, 2)) do
      M := IdentityMat(5, GF(2)); M{[3..5]}{[3..5]} := g; Add(mats, M);
    od;
  elif name = "L3x1" then
    for g in GeneratorsOfGroup(GL(3, 2)) do
      M := IdentityMat(5, GF(2)); M{[1..3]}{[1..3]} := g; Add(mats, M);
    od;
  elif name = "L3S2" then
    # GL(3,2) 가 앞 세 좌표에 작용하고 뒤 두 좌표를 맞바꾸는 군(위수 336; mu = 파노 평면 7개 + e_4 + e_5, n = 9)
    for g in GeneratorsOfGroup(GL(3, 2)) do
      M := IdentityMat(5, GF(2)); M{[1..3]}{[1..3]} := g; Add(mats, M);
    od;
    M := IdentityMat(5, GF(2)); M{[4..5]}{[4..5]} := [[0, 1], [1, 0]] * One(GF(2)); Add(mats, M);
  elif name = "L4x1" then
    for g in GeneratorsOfGroup(GL(4, 2)) do
      M := IdentityMat(5, GF(2)); M{[1..4]}{[1..4]} := g; Add(mats, M);
    od;
  else
    Error("모르는 이름 ", name);
  fi;
  return Group(List(mats, M -> Image(G.hom, M)));
end;

# 열의 중복도 mu (n 개의 0 아닌 벡터의 목록; 벡터는 정수 v = 비트들(점 번호 v + 1))로 정해지는 A_mu (= mu 를 고정하는 GL(m,2) 의 부분군)를 만든다.
# 예: n = 6, m = 5 에서 열이 e_1..e_5 와 그 합이면 SampleAMu(5, [1,2,4,8,16,31]).
SampleAMu := function(m, ints)
  local G, mu, v;
  G := GroupsOfM(m);
  mu := ListWithIdenticalEntries(2^m, 0);
  for v in ints do mu[v + 1] := mu[v + 1] + 1; od;
  return Stabilizer(G.P, mu, Permuted);
end;
