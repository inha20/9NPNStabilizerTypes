# run_m5_aplus.g
# ==============
# m <= 4 에서 필요한 값의 수 c 가 4 이상인 유형을 낸 닫힌 A 의 일부를 m = 5 로 올린다: A 의 선형 작용은 그대로 두고 뒤 좌표 (5 - m)개를 고정하는 A (+) I.
# (A (+) I 가 닫혔음은 mu 에 뒤 좌표의 기저벡터마다 서로 다르고 mu 의 다른 값과도 다른 중복도를 주면 되고, DumpAbsentTypesOfA 도 닫힘을 다시 확인한다.)
# 목적: m = 5 의 표본에서 c >= 4 인 유형이 나오는지, c <= D + 1 이 유지되는지 보는 것이다(GL(3,2) (+) I_2 인 표본은 안 나타나는 유형이 0개였다).
# 입력: m <= 4 덤프(notes/dump_absent_types_output.txt.gz)와 분할 자료(notes/compare_c_distinguishing_parts.jsonl.gz)를 scripts/dump_to_gap_data.py 로 합친 typedata_m4.g :
#   python3 -I scripts/dump_to_gap_data.py --dump notes/dump_absent_types_output.txt.gz --parts notes/compare_c_distinguishing_parts.jsonl.gz --out typedata_m4.g
# A 는 그 유형의 Gamma 에서 영벡터(점 1)의 안정화군으로 되찾는다. 고른 유형의 번호는 PICK 에 [m, |A|, 유형 번호 i, c] 로 있다(c >= 4 인 유형 36개의 번호는 위 합친 파일에서 c 로 거른 것).
# 실행 (저장소 맨 위 폴더에서):
#   gap -q -o 3g scripts/run_m5_aplus.g < /dev/null > dump_aplus.txt                                  (일반 방법: K 류 목록을 Gamma 전체에서 만든다. m = 4 에서 올린 A 는 몇 시간 걸리거나 끝나지 않는다)
#   gap -q -o 3g -c 'FAST := true; Read("scripts/run_m5_aplus.g");' < /dev/null > dump_aplus_fast.txt   (곱 구조: scripts/aplus_fast.g. K 류 목록을 m 비트 군에서 만든 것에서 얻는다)
# PICKSEL := [위치 목록] 도 같은 식으로 -c 에서 미리 줄 수 있다.
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); Read("scripts/dump_absent_types.g"); Read("scripts/aplus_fast.g");
Read("typedata_m4.g");
if not IsBound(FAST) then FAST := false; fi;

if not IsBound(PICKSEL) then PICKSEL := "all"; fi;      # "all" 이거나 PICK 의 위치 목록
PICK := [ [2, 6, 1, 4], [3, 24, 16, 4], [4, 48, 228, 4], [4, 96, 368, 4], [4, 192, 442, 4], [4, 192, 499, 4], [4, 576, 523, 4],
          [4, 1344, 586, 4], [4, 1344, 629, 4], [3, 168, 25, 4], [4, 20160, 658, 5] ];

# m 비트 정수 점들(점 = 정수 + 1) 위의 순열 a 를, 위쪽 비트를 그대로 둔 채 2^M 점 위의 순열로 올린다.
LiftPerm := function(a, m, M)
  local n2, N2;
  n2 := 2^m; N2 := 2^M;
  return PermList(List([1..N2], function(p) local x, low, hi; x := p - 1; low := x mod n2; hi := x - low;
                                   return ((low + 1)^a - 1) + hi + 1; end));
end;

ci := 0;
for pk in PICK do
  ci := ci + 1;
  if PICKSEL <> "all" and not ci in PICKSEL then continue; fi;
  rec1 := TYPEDATA[pk[3] + 1];
  if rec1.m <> pk[1] or rec1.A <> pk[2] or rec1.c <> pk[4] then Error("유형 번호가 안 맞음 ", pk); fi;
  Gam := Group(List(rec1.gg, PermList));
  A0 := Stabilizer(Gam, 1);
  if Size(A0) <> pk[2] then Error("A 의 위수 ", Size(A0), " <> ", pk[2]); fi;
  gens := List(GeneratorsOfGroup(A0), a -> LiftPerm(a, pk[1], 5));
  A5 := Group(gens, ());
  if not IsSubgroup(GroupsOfM(5).P, A5) then Error("올린 A 가 GL(5,2) 의 부분군이 아님"); fi;
  Print("# PICK ", ci, " m=", pk[1], " |A|=", pk[2], " 유형 번호 i=", pk[3], " (m<=4 에서 D=", rec1.D, " c=", rec1.c, ")\n");
  if FAST then
    V0 := GroupsOfM(pk[1]).V;
    Gamma0 := ClosureGroup(V0, A0);
    if Size(Gamma0) <> 2^pk[1] * Size(A0) then Error("Gamma0 의 위수"); fi;
    nAbs := DumpAbsentTypesOfAplus(pk[1], 5 - pk[1], Gamma0, V0, A0, ci);
  else
    nAbs := DumpAbsentTypesOfA(5, A5, ci);
  fi;
  if nAbs = fail then Error("올린 A 가 닫히지 않음"); fi;
od;
QUIT;
