# scripts/check_pstar_gl.g (Claude가 쓴 코드이고 저자 검토 전이다)
# A = GL(m,2) 전체일 때(A-궤도가 하나) 명제 P*(scripts/check_pstar_general.g 참조)를 점검한다. 노트 3절 "일반 n (7)" (파)의 (14).
# GL(m,2) 의 부분군 K 가운데 0 이 아닌 고정 벡터가 없는 것은 점의 안정자군이 아닌 극대부분군 M 에 들어간다. M 은 직선, 평면(m = 5 이면 둘), 초평면의 안정자군이고
# (m = 5 에서 Singer 정규화군 31:5 는 K 가 이행적이거나 고정 벡터를 가져 닫힌 K 를 주지 않는다) M 의 부분군 켤레류 K 마다
#   0 이 아닌 고정 벡터 없음, K 의 궤도를 모두 제자리에 두는 GL(m,2) 의 원소가 K 뿐(닫힘), N_GL(K) = K 를 거르고 K-궤도 합집합 W 로 Stab_GL(W) = K 인 것을 찾는다.
# 같은 K 가 여러 M 에서 되풀이될 수 있다(켤레를 거르지 않았다). 무작위 시드는 고정.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c 'MM := 5; MLIST := [1,2,3]; Read("scripts/check_pstar_gl.g");' < /dev/null
#   MLIST 의 번호: 1 = 직선 안정자군, 2 = 평면 안정자군, 3 = 초평면 안정자군(이 순서로 위수가 커진다).
# 줄 "PSTARGL M번호=.. |K|=.. 궤도수=.. 궤도 [..] W존재=true|false|표본만"; W 가 없으면 "PSTARGL_FAIL ..." (반례 후보).
# 한계: 표본이 아니라 M 의 모든 부분군 류를 훑지만 m = 5 에서만 돌렸다(MM = 5). 초평면 안정자군은 위수 322,560 이라 시간이 걸린다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
Read("scripts/type_driven_absent.g");
if not IsBound(MM) then MM := 5; fi;
if not IsBound(MLIST) then MLIST := [1, 2, 3]; fi;
if not IsBound(RMAX) then RMAX := 16; fi;
GG := GroupsOfM(MM);
PP := GG.P;
nn2 := 2^MM;
Om := [2..nn2];
Reset(GlobalMersenneTwister, 1);
# 점 번호 = 벡터 정수 + 1; 부분공간 = 처음 d 개 기본 벡터가 생성하는 것, 초평면 = 마지막 성분이 0 인 벡터
SubspacePts := function(d) return Filtered(Om, p -> (p - 1) < 2^d); end;
Ms := [Stabilizer(PP, SubspacePts(2), OnSets), Stabilizer(PP, SubspacePts(3), OnSets), Stabilizer(PP, SubspacePts(MM - 1), OnSets)];
FindWG := function(A, K, orbsK)
  local kp, szK, mask, i, W, total, tries;
  kp := Length(orbsK);
  szK := Size(K);
  total := 2^kp;
  for tries in [1..Minimum(80, total)] do
    mask := Random(0, total - 1);
    W := [];
    for i in [1..kp] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbsK[i]); fi; od;
    if Size(Stabilizer(A, Set(W), OnSets)) = szK then return true; fi;
  od;
  if kp > RMAX then return "표본만"; fi;
  for mask in [0..total - 1] do
    W := [];
    for i in [1..kp] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbsK[i]); fi; od;
    if Size(Stabilizer(A, Set(W), OnSets)) = szK then return true; fi;
  od;
  return false;
end;
nK := 0; nFail := 0; nSample := 0; t0 := Runtime();
for mi in MLIST do
  M := Ms[mi];
  ts := Runtime();
  cc := ConjugacyClassesSubgroups(M);
  Print("# M번호=", mi, " |M|=", Size(M), " 부분군 류 ", Length(cc), "개 (", Int((Runtime() - ts) / 1000), "초)\n");
  cnt := 0;
  for c in cc do
    K := Representative(c);
    if Size(K) = 1 then continue; fi;
    orbsK := List(Orbits(K, Om), Set);
    if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
    if Length(orbsK) < 2 then continue; fi;
    S := PP;
    for o in orbsK do S := Stabilizer(S, o, OnSets); od;
    if Size(S) <> Size(K) then continue; fi;
    if Size(Normalizer(PP, K)) <> Size(K) then continue; fi;
    res := FindWG(PP, K, orbsK);
    cnt := cnt + 1; nK := nK + 1;
    if res = "표본만" then nSample := nSample + 1; fi;
    Print("PSTARGL M번호=", mi, " |K|=", Size(K), " 궤도수=", Length(orbsK), " 궤도 ", List(orbsK, Length), " W존재=", res, "\n");
    if res = false then
      nFail := nFail + 1;
      Print("PSTARGL_FAIL M번호=", mi, " |K|=", Size(K), " 궤도 ", List(orbsK, Length), "\n");
    fi;
  od;
  Print("# M번호=", mi, " 끝: 시험한 K ", cnt, "개 (", Int((Runtime() - ts) / 1000), "초)\n");
od;
Print("# 합계 M=", MM, ": 시험한 K ", nK, "개, W 없음 ", nFail, "개, 표본만 ", nSample, "개 (", Int((Runtime() - t0) / 1000), "초)\n");
QUIT;
