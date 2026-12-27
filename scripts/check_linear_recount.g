# scripts/check_linear_recount.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 선형 문제의 독립 재계산: scripts/check_linear_closed.g가 준 닫힌 류별 값 (|N/H|, D_lin, c_lin)을 다른 코드로 다시 센다.
# 첫 계산과 다른 점: (1) N = N_G(H)를 라이브러리 Normalizer로 구한다(첫 계산은 궤도 분할의 안정자군을 썼다). (2) N/H의 작용은 Action(N, 궤도들, OnSets)로 구하고 핵이 H인지 위수로 확인한다.
#   (3) 구별수는 색 수 d를 올려 가며 "N/H에서 안정자군이 자명한 d-색칠이 있는가"를 무작위 탐색과 전수 탐색(궤도 열거)으로 정한다.
#   (4) c_lin은 N/H 위의 구별 색칠(자명한 안정자군) 가운데 G 안 안정자군의 위수가 |H|인 것이 있는 최소 색 수로 정한다(그런 색칠만 H를 안정자군으로 가질 수 있다).
# 값이 정해지지 않으면(전수 탐색 한도 초과) 줄에 "미정"이라 적는다.
# 쓰는 법(저장소 맨 위 폴더):
#   b = 2, 3, 4: gap -q -o 3g -c "RB := 4;" scripts/check_linear_recount.g < /dev/null      (ConjugacyClassesSubgroups로 닫힌 류를 모두 만든다)
#   b = 5: gap -q -o 3g -c "RB := 5; CLASSFILE := \"notes/linear_closed_classes_b5.g\"; FROMIDX := 1; TOIDX := 210;" scripts/check_linear_recount.g < /dev/null
# 바꿀 값: RB(기본 4), CLASSFILE, FROMIDX, TOIDX, RSEED(기본 7), RTRY(무작위 시도 수; 기본 400), EXLIM(전수 탐색 색칠 수의 한도; 기본 400000)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(RB) then RB := 4; fi;
if not IsBound(CLASSFILE) then CLASSFILE := ""; fi;
if not IsBound(RSEED) then RSEED := 7; fi;
if not IsBound(RTRY) then RTRY := 400; fi;
if not IsBound(EXLIM) then EXLIM := 400000; fi;
Reset(GlobalMersenneTwister, RSEED);
vecs := NormedRowVectors(F^RB);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(RB, 2)), g -> Permutation(g, vecs, OnRight)));

# 부류(점 집합)들을 하나씩 제자리에 두는 G의 원소들의 군
FixAll := function(parts)
  local st, c;
  st := G;
  for c in parts do
    if Size(st) > 1 and Length(c) < npts then st := Stabilizer(st, c, OnSets); fi;
  od;
  return st;
end;

# 점 [1..Length(col)] 위의 색칠 col(색 1..d)이 순열군 A에서 갖는 안정자군
StabCol := function(A, col, d)
  local st, c, cls;
  st := A;
  for c in [1 .. d - 1] do
    if Size(st) > 1 then
      cls := Filtered([1 .. Length(col)], i -> col[i] = c);
      if Length(cls) > 0 and Length(cls) < Length(col) then st := Stabilizer(st, cls, OnSets); fi;
    fi;
  od;
  return st;
end;

# 부분 색칠 col(부류마다 색)이 점 위에서 G에 주는 안정자군
GStabCol := function(parts, col, d, stop)
  local st, c, pts;
  st := G;
  for c in [1 .. d - 1] do
    pts := Union(parts{Filtered([1 .. Length(col)], i -> col[i] = c)});
    if Length(pts) > 0 and Length(pts) < npts then st := Stabilizer(st, pts, OnSets); fi;
    if Size(st) = stop then return st; fi;
  od;
  return st;
end;

# A의 위수와 같은 길이의 궤도(정칙궤도)를 가진 d-색칠 대표들의 목록. 한도를 넘으면 fail
RegularReps := function(A, k, d)
  local reps, j, orbs, o, sz, col, x;
  if d ^ k > EXLIM and not (d = 2 and k <= 22) then return fail; fi;
  sz := Size(A);
  reps := [];
  if d = 2 then
    for j in [0 .. QuoInt(k, 2)] do
      orbs := Orbits(A, Combinations([1 .. k], j), OnSets);
      for o in orbs do
        if Length(o) = sz then
          col := ListWithIdenticalEntries(k, 2);
          for x in o[1] do col[x] := 1; od;
          Add(reps, col);
        fi;
      od;
    od;
    return reps;
  fi;
  orbs := Orbits(A, Tuples([1 .. d], k), Permuted);
  for o in orbs do
    if Length(o) = sz then Add(reps, o[1]); fi;
  od;
  return reps;
end;

# 순열군 A(점 [1..k]) 위에 안정자군이 자명한 d-색칠이 있는가. true, false, fail(미정)
HasDist := function(A, k, d)
  local t, col, reps;
  if Size(A) = 1 then return true; fi;
  if d ^ k < Size(A) then return false; fi;
  for t in [1 .. RTRY] do
    col := List([1 .. k], i -> Random([1 .. d]));
    if Size(StabCol(A, col, d)) = 1 then return true; fi;
  od;
  reps := RegularReps(A, k, d);
  if reps = fail then return fail; fi;
  return Length(reps) > 0;
end;

# 구별수: 가장 작은 d (k개 점을 서로 다른 색으로 칠하면 항상 자명하므로 d <= k)
DistNum := function(A, k)
  local d, r;
  if Size(A) = 1 then return 1; fi;
  for d in [2 .. k] do
    r := HasDist(A, k, d);
    if r = fail then return fail; fi;
    if r then return d; fi;
  od;
  return k;
end;

# H(부류 parts, N/H의 작용 A)를 안정자군으로 갖는 c-색칠이 있는가. true, false, fail(미정)
ClinHas := function(H, parts, A, c)
  local k, hs, t, col, reps, r;
  k := Length(parts);
  hs := Size(H);
  for t in [1 .. RTRY] do
    col := List([1 .. k], i -> Random([1 .. c]));
    if Size(StabCol(A, col, c)) = 1 then
      if Size(GStabCol(parts, col, c, hs)) = hs then return true; fi;
    fi;
  od;
  reps := RegularReps(A, k, c);
  if reps = fail then return fail; fi;
  for r in reps do
    if Size(GStabCol(parts, r, c, hs)) = hs then return true; fi;
  od;
  return false;
end;

ClinNum := function(H, parts, A, D)
  local c, r;
  if Size(H) = Size(G) then return 1; fi;
  for c in [Maximum(2, D) .. Length(parts)] do
    r := ClinHas(H, parts, A, c);
    if r = fail then return fail; fi;
    if r then return c; fi;
  od;
  return Length(parts);
end;

RecountOne := function(H, idx, tot, tag)
  local t0, parts, k, hc, N, A, kerok, D, c, szs;
  t0 := Runtime();
  parts := SortedList(List(Orbits(H, [1 .. npts]), Set));
  k := Length(parts);
  szs := SortedList(List(parts, Length));
  hc := Size(FixAll(parts)) = Size(H);
  N := Normalizer(G, H);
  A := Action(N, parts, OnSets);
  kerok := Size(N) = Size(A) * Size(H);
  D := DistNum(A, k);
  if D = fail then c := fail; else c := ClinNum(H, parts, A, D); fi;
  Print("REC b=", RB, " ", tag, "=", idx, "/", tot, " |H|=", Size(H), " k=", k, " 궤도크기=", szs, " |N/H|=", Size(A),
        " D=", D, " c=", c, " 닫힘=", hc, " 핵=", kerok, " ", Runtime() - t0, " ms\n");
  return [Size(H), k, szs, Size(A), D, c, hc, kerok];
end;

# 실행(LIBONLY가 정해져 있으면 함수 정의까지만 읽는다; scripts/search_linear_b6.g가 그렇게 쓴다)
if not IsBound(LIBONLY) then
reslist := [];
if CLASSFILE = "" then
  cl := ConjugacyClassesSubgroups(G);
  cnt := 0;
  for i in [1 .. Length(cl)] do
    H := Representative(cl[i]);
    parts := SortedList(List(Orbits(H, [1 .. npts]), Set));
    if Size(FixAll(parts)) = Size(H) then
      cnt := cnt + 1;
      Add(reslist, RecountOne(H, i, Length(cl), "류"));
    fi;
  od;
  Print("REC 요약 b=", RB, ": 부분군 류 ", Length(cl), "개 중 닫힌 류 ", cnt, "개\n");
else
  Read(CLASSFILE);
  if not IsBound(FROMIDX) then FROMIDX := 1; fi;
  if not IsBound(TOIDX) then TOIDX := Length(CLASSGENS); fi;
  for i in [FROMIDX .. TOIDX] do
    H := Group(Concatenation([()], List(CLASSGENS[i], l -> PermList(l))));
    if not ForAll(GeneratorsOfGroup(H), g -> g in G) then Print("REC 오류: 번호 ", i, " 생성원이 G에 없다\n"); fi;
    Add(reslist, RecountOne(H, i, Length(CLASSGENS), "번호"));
  od;
fi;
Print("REC 끝 b=", RB, ": 줄 ", Length(reslist), "개, 구별수 미정 ", Number(reslist, r -> r[5] = fail), "개, c 미정 ", Number(reslist, r -> r[6] = fail),
      "개, 닫히지 않음 ", Number(reslist, r -> not r[7]), "개, 핵 불일치 ", Number(reslist, r -> not r[8]), "개\n");
fi;
