# scripts/check_all_subgroups_A.g
# 노트 3절 "일반 n (7)" (파)의 (7): GL(m,2) 의 부분군 류 전체(A 가 닫혔는지와 무관)에서 안 나타나는 닫힌 K 의 c <= D + 1 을 점검한다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. c <= D + 1 은 Γ = V ⋊ A 가 AGL(m,2) 의 부분군이면 A 가 B_n 의 A_μ 꼴로 닫혔는지와 상관없이 말이 되는 명제이다.
#   이 스크립트는 scripts/check_m6_sample.g 의 RunSample6 을 GL(m,2) 의 부분군 류 대표마다 부른다(A 의 닫힘은 확인하지 않는다).
#   RunSample6 은 안 나타나는 닫힌 K 마다 D 를 구하고 S = K 인 정칙 D-색칠(c = D)이나 좋은 K-궤도 o(Stab_S(o) = K; c <= D + 1)가 있는지 본다.
#   둘 다 없으면 상태 NONE 이고 그 유형이 c <= D + 1 의 반례일 수 있다.
# 출력: 류마다 요약 한 줄과 안 나타나는 K 마다 줄 R (check_m6_sample.g 머리말 참조).
#
# 사용 (저장소 맨 위 폴더에서):
#   gap -q -o 4g -c 'M := 3; Read("scripts/check_all_subgroups_A.g");' < /dev/null
#   선택: FROM := a; TO := b (류 번호 범위; 기본은 전부);  m = 4 는 류가 137개이고 큰 A 에서 오래 걸린다.
# 한계: 류 번호(ConjugacyClassesSubgroups 의 순서)는 GAP 세션마다 다를 수 있다. 류 대표 A 의 위수를 이름에 적는다.
SKIPACLOSED := true;
Read("scripts/check_m6_sample.g");
G := GroupsOfM(M);
Reset(GlobalMersenneTwister, 1);
ccP := ConjugacyClassesSubgroups(G.P);
Print("# m=", M, " GL(m,2) 의 부분군 류 ", Length(ccP), "개\n");
if not IsBound(FROM) then FROM := 1; fi;
if not IsBound(TO) then TO := Length(ccP); fi;
for ci in [FROM..TO] do
  A := Representative(ccP[ci]);
  RunSample6(M, A, Concatenation("m", String(M), "_cls", String(ci), "_|A|=", String(Size(A))));
od;
QUIT;
