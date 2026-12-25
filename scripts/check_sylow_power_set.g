# check_sylow_power_set.g
# 2^j 점 위 대칭군 S_(2^j) 의 Sylow 2-부분군 Y_j (위수 2^(2^j - 1)) 가 점의 부분집합 2^(2^j)개 위에 하는 작용에서
# 부분집합 안정화군의 최소 위수 delta_j 를 j = 0, ..., 4 에서 전수로 센다.
# 노트 4절 "부분집합 위의 정칙 궤도와 2-군" 이 소개하는 Gluck(arXiv:2412.17976) 서두의 사실(요지: S_(2^n) 의 Sylow 2-부분군은
# 점의 멱집합 위에 정칙 궤도를 갖지 않는다; n = 0, 1 은 자명하게 갖는다)의 작은 경우를 직접 센 것이다.
# 이 파일은 그 사실의 증명이 아니라 j <= 4 에서의 계산 확인이다(그 논문은 초록과 서론만 읽었다).
#
# 출력: j, |Y_j|, delta_j, 안정화군 위수가 delta_j 인 부분집합의 수 / 전체.
#
# 실행 (저장소 맨 위 폴더에서):
#   gap -A -q -o 3g scripts/check_sylow_power_set.g < /dev/null
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

SizeScreen([250, 25]);

DeltaOfY := function(j)
  local n, Y, best, cnt, mask, S, st;
  n := 2^j;
  Y := SylowSubgroup(SymmetricGroup(n), 2);
  Assert(0, Size(Y) = 2^(n - 1));
  best := infinity; cnt := 0;
  for mask in [0 .. 2^n - 1] do
    S := Filtered([1 .. n], i -> (QuoInt(mask, 2^(i - 1)) mod 2) = 1);
    st := Size(Stabilizer(Y, S, OnSets));
    if st < best then best := st; cnt := 1;
    elif st = best then cnt := cnt + 1; fi;
  od;
  Print("j = ", j, ": |Y_j| = ", Size(Y), ", delta_j = ", best, ", 안정화군 위수가 delta_j 인 부분집합 ", cnt, "개 / ", 2^n, "개",
        ", 정칙 부분집합이 있는가: ", best = 1, "\n");
  return best;
end;

for j in [0 .. 4] do DeltaOfY(j); od;
QUIT;
