# run_m5_n6_mus.g
# ===============
# n = 6 이고 m = 5 인 닫힌 군의 A_mu 다섯 개(열 6개가 F_2^5 를 생성하고 관계의 무게가 w = 6, 5, 4, 3, 2 인 mu)에서 안 나타나는 유형을 덤프한다.
# 목적: m = 5 의 유형 쪽 파이프라인(scripts/dump_absent_types.g 의 DumpAbsentTypesOfA)을 B_n 쪽에서 따로 센 값과 견주는 것이다.
# B_n 쪽(notes/extract_absent_types_output.txt)에서 n = 6, m = 5 의 안 나타나는 류는 6개이고 모양(|A_mu|, |K|, k, K-궤도 크기)이 이 덤프의 6개와 같다.
# 실행 (저장소 맨 위 폴더에서; 7분쯤):
#   gap -q -o 4g scripts/run_m5_n6_mus.g < /dev/null > dump_n6.txt
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); Read("scripts/dump_absent_types.g");
MUS := [ ["w6", [1,2,4,8,16,31]], ["w5", [1,2,4,8,15,16]], ["w4", [1,2,4,7,8,16]], ["w3", [1,2,3,4,8,16]], ["w2", [1,1,2,4,8,16]] ];
ci := 0;
for pr in MUS do
  ci := ci + 1;
  Print("# MU ", pr[1], " ", pr[2], "\n");
  DumpAbsentTypesOfA(5, SampleAMu(5, pr[2]), ci);
od;
QUIT;
