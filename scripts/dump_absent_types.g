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
