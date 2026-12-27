# scripts/check_gl_point_distinguishing.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (22)의 명제 KB (iv): GL(b,2)가 F_2^b의 0이 아닌 벡터 2^b - 1개 위에서 갖는 구별수 D(b)를 b = 2..6에서 구한다.
# D(b) = (자명한 안정자군을 가진 q색칠이 있는 가장 작은 q). q색칠 = 점을 q개의 부류(빈 부류도 허용)로 나눈 것이고 안정자군은 모든 부류를 각각 보존하는 원소들이다.
# 방법: q = 2부터 올라가며 q색칠을 찾는다. 점의 수 k가 작으면 q^k개를 전수로 보아 "없음"까지 확인하고(전수 한도 EXMAX 이하), 크면 무작위 색칠 TRIES개로 찾기만 한다.
# 전수로 "없음"이 확인된 q까지의 값만 정확한 하계이고, 무작위로 찾은 경우는 D <= q만 말한다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g scripts/check_gl_point_distinguishing.g < /dev/null   (COMPAT: 약 1분)
if not IsBound(BMAX) then BMAX := 6; fi;
if not IsBound(EXMAX) then EXMAX := 40000; fi;
if not IsBound(TRIES) then TRIES := 400; fi;
SizeScreen([1000, 24]);
Reset(GlobalMersenneTwister, 20261227);

# 길이 k의 무작위 q색칠
RandCol := function(k, q)
  return List([1 .. k], j -> Random([1 .. q]));
end;

# 색칠 col (길이 k의 목록, 값 1..q)의 안정자군 (모든 부류를 각각 보존)
StabCol := function(G, col, q)
  local H, i, S;
  H := G;
  for i in [1 .. q - 1] do
    S := Filtered([1 .. Length(col)], j -> col[j] = i);
    if Length(S) > 0 and Length(S) < Length(col) then
      H := Stabilizer(H, S, OnSets);
      if Size(H) = 1 then return H; fi;
    fi;
  od;
  return H;
end;

for b in [2 .. BMAX] do
  k := 2^b - 1;
  G := Action(GL(b, 2), Elements(GF(2)^b){[2 .. 2^b]}, OnRight);
  Print("DIST b=", b, " 점 ", k, "개, |GL(b,2)|=", Size(G), "\n");
  found := false; q := 1; allexh := true;
  while not found and q < 8 do
    q := q + 1;
    if q^k <= EXMAX then
      cnt := 0; good := 0;
      for col in Tuples([1 .. q], k) do
        cnt := cnt + 1;
        if Size(StabCol(G, col, q)) = 1 then good := good + 1; fi;
      od;
      Print("DIST   q=", q, " 전수 ", cnt, "개 중 안정자군이 자명한 색칠 ", good, "개\n");
      if good > 0 then found := true; fi;
    else
      tr := 0;
      while not found and tr < TRIES do
        tr := tr + 1;
        col := RandCol(k, q);
        if Size(StabCol(G, col, q)) = 1 then found := true; fi;
      od;
      Print("DIST   q=", q, " 무작위 ", tr, "개 시도: 안정자군이 자명한 색칠 ", found, "\n");
      if not found then allexh := false; fi;
    fi;
  od;
  if found then
    if allexh and q = 2 then
      Print("DIST 결과 b=", b, ": D = 2 (1색칠은 군이 자명하지 않아 안 되고 2색칠에서 자명한 안정자군을 찾았다)\n");
    elif allexh then
      Print("DIST 결과 b=", b, ": D = ", q, " (더 작은 q는 모두 전수로 없음을 확인했고 ", q, "색칠에서 자명한 안정자군을 찾았다)\n");
    else
      Print("DIST 결과 b=", b, ": D <= ", q, " (무작위로 찾았다; 하계는 전수로 확인한 q까지만이다)\n");
    fi;
  fi;
od;
QUIT_GAP(0);
