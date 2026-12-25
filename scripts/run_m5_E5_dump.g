# run_m5_E5_dump.g
# ================
# A = E_5 (위수 16)의 안 나타나는 유형 420개를 scripts/dump_absent_types.g 의 줄 형식으로 덤프한다.
# 명제 I, H(d)와 정리 G가 E_5 에서 낳는 값(P 가 2-군이므로 c = D = 3, lc = lc_N = 4)을 같은 파이프라인(compare_c_distinguishing.py,
# analyze_lc_normalizer.py)이 다시 내는지 보는 일관성 점검의 입력이다. 이 값들은 정리이므로 새로운 시험이 아니다.
# 실행 (저장소 맨 위 폴더에서; 15분쯤):
#   gap -q -o 4g scripts/run_m5_E5_dump.g < /dev/null > dump_E5.txt
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); Read("scripts/dump_absent_types.g"); Read("scripts/run_E_family_absent.g");
GrpE5 := EFamilyGroup(5);
Print("# E_5 |E|=", Size(GrpE5), "\n");
DumpAbsentTypesOfA(5, GrpE5, 1);
QUIT;
