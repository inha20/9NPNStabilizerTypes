# scripts/check_d1_fixed_point_free.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 닫힌 A 에서 고정점이 없는 K 의 D = 1 점검. 노트 3절 "일반 n (7)" (파)의 (15).
# m <= 4 의 닫힌 A 에서 N_Γ(K) = K 인 닫힌 K 19개(노트 (9))는 모두 고정점을 가진다. 그러면 "닫힌 A 에서 D = 1 이면 K 는 고정점을 가진다"가 성립하는지
# (성립하면 환원 명제 P* 가 닫힌 A 의 D = 1 문제 전체를 덮는다) 알고 싶다. 이 스크립트는 scripts/check_pstar_general.g 가 만드는 닫힌 A 마다
#   선형부분 K~ <= A (0 이 아닌 고정 벡터 없음)와 V 의 K~ 에 관한 코호몰로지 류(ComplementClassesRepresentatives)로 K ∩ V = 1 인 K 를 만들고,
# 고정점이 없는 K 가운데 Γ = V ⋊ A 에서 닫혔고 N_Γ(K) = K 인 것을 골라 나타나는지 센다(저장소의 AppearsPair, 정의 그대로).
# 줄 "FPF 이름 |A|=.. |K|=.. k=.. 궤도 [..] 나타남=true|false"; 안 나타나면 "FPF_ABSENT ..." 을 더 적는다(닫힌 A 에서 D = 1 인 반례). 고정점이 있는 K 는 P* 점검이 맡는다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'MM := 5; ASIZE := 4000; Read("scripts/check_d1_fixed_point_free.g");' < /dev/null
#   m = 6 의 기하적인 A1: gap -q -o 3g -c 'NOREAD := true; NOQUIT := true; Read("scripts/check_d1_fixed_point_free.g"); Read("scripts/check_pstar_m6_geometric.g"); Print(nFPF, " ", nFPFabs, "\n"); QUIT_GAP(0);' < /dev/null
# 한계: scripts/check_pstar_general.g 와 같다(닫힌 A 의 표본). K 는 V-켤레류까지만 나누고 Γ-켤레류로는 거르지 않아 같은 K 가 되풀이될 수 있다.
nFPF := 0; nFPFabs := 0;
FPFTest := function(A, tag)
  local V, Gam, cc, c, Kb, W, comps, K, orbsK, pres, cnt;
  V := GG.V;
  Gam := ClosureGroup(V, A);
  cc := ConjugacyClassesSubgroups(A);
  cnt := 0;
  for c in cc do
    Kb := Representative(c);
    if Size(Kb) = 1 then continue; fi;
    if HasFixedVec(Kb) then continue; fi;
    W := ClosureGroup(V, Kb);
    comps := ComplementClassesRepresentatives(W, V);
    for K in comps do
      orbsK := List(Orbits(K, [1..nn2]), Set);
      if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
      if Length(orbsK) < 2 then continue; fi;
      if Size(Normalizer(Gam, K)) <> Size(K) then continue; fi;
      if not ClosedInGroup(Gam, K, orbsK) then continue; fi;
      pres := AppearsPair(Gam, K, orbsK);
      nFPF := nFPF + 1; cnt := cnt + 1;
      Print("FPF ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 궤도 ", List(orbsK, Length), " 나타남=", pres, "\n");
      if not pres then
        nFPFabs := nFPFabs + 1;
        Print("FPF_ABSENT ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 궤도 ", List(orbsK, Length), "\n");
      fi;
    od;
  od;
  return [Length(cc), cnt];
end;
TESTFUNC := FPFTest;
# NOREAD 가 있으면 함수만 정의하고 끝낸다(다른 스크립트, 예: scripts/check_pstar_m6_geometric.g 가 이어서 읽는다)
if not IsBound(NOREAD) then
  NOQUIT := true;
  Read("scripts/check_pstar_general.g");
  Print("# FPF 합계: 고정점 없는 D = 1 닫힌 K ", nFPF, "개, 안 나타나는 것 ", nFPFabs, "개\n");
  QUIT_GAP(0);
fi;
