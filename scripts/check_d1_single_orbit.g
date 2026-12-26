# scripts/check_d1_single_orbit.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (9): D = 1 (N_Γ(K) = K)인 닫힌 K (K ∩ V = 1, k >= 2) 마다 다음을 적는다.
#   (가) 좋은 단일 궤도가 있는가: Stab_Γ(o) = K 인 K-궤도 o. D = 1 이면 정칙 색칠은 상수색칠뿐이라 S = Γ 이고 J(o) = Stab_Γ(o) 이다.
#   (나) K 가 나타나는가: 합집합 U 로 Stab_Γ(U) = K 인 것(저장소의 AppearsPair; 끝까지 훑는다).
#   (다) A 가 닫혔는가: GL(m,2) 에서 A-궤도(0 이 아닌 벡터 위)를 모두 제자리에 두는 원소 전체의 위수가 |A| 인가.
#   (라) K 의 AGL(m,2) 안의 닫힘(K-궤도를 모두 제자리에 두는 AGL(m,2) 의 원소 전체)의 위수.
# 좋은 단일 궤도가 없으면 K-궤도마다 |Stab_Γ(o)| 와 Stab_Γ(U) = K 인 합집합 U(K-궤도 번호의 목록; 보수는 같은 안정화군이라 한쪽만)를 적는다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'M := 4; CMIN := 1; CMAX := 134; Read("scripts/check_d1_single_orbit.g");' < /dev/null
#   M := 3 이면 류 15개 전부. CMIN, CMAX 는 GL(m,2) 의 부분군 류 번호 범위(기본은 전부), CLIST 가 있으면 그 번호만.
# 출력: 줄 "D1K M=.. class=.. |A|=.. Aclosed=.. |K|=.. k=.. 궤도 .. |AGL-닫힘|=.. 좋은단일궤도=.. 나타남=..", 단일 궤도가 없는 K 는 이어서 줄 "  단일 궤도 안정화군 위수 .. ; 나타나게 하는 합집합 ..".
#   류마다 "# 류 .. 끝" 줄. 류 번호는 GAP 세션마다 다를 수 있어 |A| 를 같이 적는다.
# 한계: m = 4 의 류 135–137(위수 1,344, 2,520, 20,160인 큰 A)은 K 목록을 만드는 데 오래 걸릴 것으로 보아 돌리지 않았다(CMAX := 134). 저장소의 type_driven_absent.g, analyze_two_group_absent.g 를 읽는다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
Read("scripts/type_driven_absent.g");
Read("scripts/analyze_two_group_absent.g");
if not IsBound(M) then M := 3; fi;
if not IsBound(CMIN) then CMIN := 1; fi;
if not IsBound(CMAX) then CMAX := 100000; fi;
G := GroupsOfM(M);
n2 := 2^M;
AGLf := ClosureGroup(G.V, G.P);
ClosureIn := function(G0, K)
  local T, o;
  T := G0;
  for o in Orbits(K, [1..n2]) do
    if Length(o) < n2 then T := Stabilizer(T, Set(o), OnSets); fi;
  od;
  return T;
end;
ccP := ConjugacyClassesSubgroups(G.P);
Print("# M=", M, " GL(m,2) 의 부분군 류 ", Length(ccP), "개\n");
for ci in [1..Length(ccP)] do
  if ci < CMIN or ci > CMAX then continue; fi;
  if IsBound(CLIST) and not ci in CLIST then continue; fi;
  A := Representative(ccP[ci]);
  Aclosed := Size(ClosureIn(G.P, A)) = Size(A);
  Gam := ClosureGroup(G.V, A);
  Ks := KListOfA(n2, Gam, G.V, A);
  for K in Ks do
    if Size(K) = 1 then continue; fi;
    orbsK := OrbSets(K, n2);
    if Length(orbsK) < 2 then continue; fi;
    if not ClosedInGroup(Gam, K, orbsK) then continue; fi;
    if Size(Normalizer(Gam, K)) <> Size(K) then continue; fi;
    stabs := List(orbsK, o -> Size(Stabilizer(Gam, o, OnSets)));
    single := ForAny(stabs, s -> s = Size(K));
    pres := AppearsPair(Gam, K, orbsK);
    Print("D1K M=", M, " class=", ci, " |A|=", Size(A), " Aclosed=", Aclosed, " |K|=", Size(K), " k=", Length(orbsK),
          " 궤도 ", List(orbsK, Length), " |AGL-닫힘|=", Size(ClosureIn(AGLf, K)), " 좋은단일궤도=", single, " 나타남=", pres, "\n");
    if not single then
      wit := [];
      k := Length(orbsK);
      for mask in [1..2^(k-1)-1] do
        U := SetOfMask(orbsK, mask);
        if Size(Stabilizer(Gam, U, OnSets)) = Size(K) then Add(wit, List(Filtered([2..k], i -> (QuoInt(mask, 2^(i-2)) mod 2) = 1), i -> Length(orbsK[i]))); fi;
      od;
      Print("  단일 궤도 안정화군 위수 ", stabs, " ; 나타나게 하는 합집합(첫 궤도를 뺀 쪽의 궤도 크기) ", wit, "\n");
    fi;
  od;
  Print("# 류 ", ci, " |A|=", Size(A), " 끝\n");
od;
QUIT;
