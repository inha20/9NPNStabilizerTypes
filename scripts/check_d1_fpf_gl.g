# scripts/check_d1_fpf_gl.g (Claude가 쓴 코드이고 저자 검토 전이다)
# A = GL(m,2) 전체, Γ = AGL(m,2) 일 때 고정점이 없는 K (K ∩ V = 1)의 D = 1 점검. 노트 3절 "일반 n (7)" (파)의 (15).
# 선형부분 K~ ≤ GL(m,2) 가 0 이 아닌 고정 벡터를 가지면 K 는 D = 1 이 아니다(t_v 가 K 를 정규화한다). 고정 벡터가 없는 K~ 는 점의 안정자군이 아닌 극대부분군 M(직선, 평면,
# 초평면의 안정자군; Singer 정규화군은 닫힌 K 를 주지 않는다) 에 들어간다. M 의 부분군 켤레류 K~ 마다 V 의 코호몰로지 류(ComplementClassesRepresentatives)로 K 를 만들고
# 고정점이 없고 Γ 에서 닫혔고 N_Γ(K) = K 인 K 가 나타나는지(저장소의 AppearsPair, 정의 그대로) 센다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c 'MM := 5; MLIST := [1,2]; Read("scripts/check_d1_fpf_gl.g");' < /dev/null   (MLIST: 1 = 직선, 2 = 평면, 3 = 초평면 안정자군)
# 줄 "FPFGL M번호=.. |K~|=.. |K|=.. k=.. 궤도 [..] 나타남=true|false", 안 나타나면 "FPFGL_ABSENT ..." 을 더 적는다. 같은 K 가 되풀이될 수 있다(켤레를 거르지 않았다).
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
Read("scripts/type_driven_absent.g");
if not IsBound(MM) then MM := 5; fi;
if not IsBound(MLIST) then MLIST := [1, 2]; fi;
GG := GroupsOfM(MM);
PP := GG.P;
nn2 := 2^MM;
Om := [2..nn2];
Reset(GlobalMersenneTwister, 1);
Gam := ClosureGroup(GG.V, PP);
SubspacePts := function(d) return Filtered(Om, p -> (p - 1) < 2^d); end;
Ms := [Stabilizer(PP, SubspacePts(2), OnSets), Stabilizer(PP, SubspacePts(3), OnSets), Stabilizer(PP, SubspacePts(MM - 1), OnSets)];
nK := 0; nAbs := 0; t0 := Runtime();
for mi in MLIST do
  M := Ms[mi];
  ts := Runtime();
  cc := ConjugacyClassesSubgroups(M);
  Print("# M번호=", mi, " |M|=", Size(M), " 부분군 류 ", Length(cc), "개 (", Int((Runtime() - ts) / 1000), "초)\n");
  cnt := 0; nKt := 0;
  for c in cc do
    Kb := Representative(c);
    if Size(Kb) = 1 then continue; fi;
    if ForAny(Orbits(Kb, Om), o -> Length(o) = 1) then continue; fi;
    nKt := nKt + 1;
    W := ClosureGroup(GG.V, Kb);
    comps := ComplementClassesRepresentatives(W, GG.V);
    for K in comps do
      orbsK := List(Orbits(K, [1..nn2]), Set);
      if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
      if Length(orbsK) < 2 then continue; fi;
      if not ClosedInGroup(Gam, K, orbsK) then continue; fi;
      if Size(Normalizer(Gam, K)) <> Size(K) then continue; fi;
      pres := AppearsPair(Gam, K, orbsK);
      nK := nK + 1; cnt := cnt + 1;
      Print("FPFGL M번호=", mi, " |K~|=", Size(Kb), " |K|=", Size(K), " k=", Length(orbsK), " 궤도 ", List(orbsK, Length), " 나타남=", pres, "\n");
      if not pres then
        nAbs := nAbs + 1;
        Print("FPFGL_ABSENT M번호=", mi, " |K|=", Size(K), " k=", Length(orbsK), " 궤도 ", List(orbsK, Length), "\n");
      fi;
    od;
  od;
  Print("# M번호=", mi, " 끝: 고정 벡터 없는 K~ ", nKt, "류, 고정점 없는 D = 1 닫힌 K ", cnt, "개 (", Int((Runtime() - ts) / 1000), "초)\n");
od;
Print("# 합계 M=", MM, ": 고정점 없는 D = 1 닫힌 K ", nK, "개, 안 나타나는 것 ", nAbs, "개 (", Int((Runtime() - t0) / 1000), "초)\n");
QUIT;
