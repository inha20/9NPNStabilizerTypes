# scripts/check_affstab.g
# scripts/affstab.c(점 색칠의 아핀 안정화군 위수를 정의 그대로 세는 C 도구)를 GAP 의 집합 안정자와 견준다. Claude가 쓴 코드이고 저자 검토 전이다.
# 유형 자료(TYPEDATA)의 유형마다 K-궤도의 무작위 색칠(색 2~4개) NREP 개를 만들어 AGL(m,2) 안의 안정화군 위수를 두 방법으로 센다:
#   GAP : AGL(m,2) 를 점 2^m 개 위의 순열군(평행이동, 좌표 호환, 좌표 순환, 가로변환이 낳는 군)으로 만들고 색 부류마다 OnSets 안정자를 차례로 잡는다.
#   C   : scripts/affstab.c (되돌이 탐색; cap = -1 이면 끝까지 센다).
# 덤프의 점 번호가 이 부호화(점 x+1 <-> F_2^m 의 벡터 x; 평행이동 = 비트 뒤집기)와 같다는 것도 점검한다(유형의 Γ 가 AGL(m,2) 안에 드는가).
#
# 사용 (저장소 맨 위 폴더에서):
#   gcc -O2 -o affstab scripts/affstab.c
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; CBIN := "./affstab"; CTMP := "./tmp_va"; STEP := 7; NREP := 4; Read("scripts/check_affstab.g"); QUIT;' < /dev/null
#   gap -q -o 3g -c 'DATAFILE := "typedata_m5_n7.g"; CBIN := "./affstab"; CTMP := "./tmp_va"; STEP := 1; NREP := 4; Read("scripts/check_affstab.g"); QUIT;' < /dev/null
#   (실행 시간은 둘을 합쳐 1분 안쪽.)
#   선택: STEP := a (유형 번호를 a 칸씩 건너뜀; 기본 1), NREP := 4, SEED := 99
# 출력: 불일치가 있으면 줄마다, 끝에 "검증: 색칠 N개(그 가운데 안정화군 > K 인 것 M개), 불일치 X개; Γ 가 AGL 안에 안 드는 유형 Y개".

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(DATAFILE) then Error("DATAFILE 을 먼저 정한다"); fi;
if not IsBound(STEP) then STEP := 1; fi;
if not IsBound(NREP) then NREP := 4; fi;
if not IsBound(SEED) then SEED := 99; fi;
if not IsBound(CBIN) then Error("CBIN(affstab 실행 파일의 경로)을 먼저 정한다"); fi;
if not IsBound(CTMP) then Error("CTMP(임시 파일 경로 접두어)를 먼저 정한다"); fi;
Read(DATAFILE);
Reset(GlobalMersenneTwister, SEED);
nc := 0;

BitsToIdx := function(b) return 1 + Sum([1..Length(b)], i -> b[i] * 2^(i-1)); end;
IdxToBits := function(idx, m)
  local b;
  b := CoefficientsQadic(idx - 1, 2);
  return Concatenation(b, ListWithIdenticalEntries(m - Length(b), 0));
end;

MakeAGL := function(m)
  local n, PermOfBits, trans, swap12, cyc, tv;
  n := 2^m;
  PermOfBits := function(f) return PermList(List([1..n], idx -> BitsToIdx(f(IdxToBits(idx, m))))); end;
  trans := PermOfBits(function(b) local c; c := ShallowCopy(b); c[1] := (c[1] + 1) mod 2; return c; end);
  swap12 := PermOfBits(function(b) local c; c := ShallowCopy(b); c[1] := b[2]; c[2] := b[1]; return c; end);
  cyc := PermOfBits(function(b) return Concatenation(b{[2..Length(b)]}, [b[1]]); end);
  tv := PermOfBits(function(b) local c; c := ShallowCopy(b); c[2] := (b[2] + b[1]) mod 2; return c; end);
  return Group(trans, swap12, cyc, tv);
end;

# K-궤도의 색칠 chi 의 G-안정화군(색 부류마다 OnSets 안정자를 차례로 잡는다)
StabOfColoring := function(G, orbs, chi)
  local H, cl, idx;
  H := G;
  for cl in Set(chi) do
    idx := Filtered([1 .. Length(chi)], j -> chi[j] = cl);
    H := Stabilizer(H, Union(orbs{idx}), OnSets);
  od;
  return H;
end;

# C 도구(점 색칠 한 개, cap = -1 은 끝까지 센다)
CountOne := function(m, col)
  local inf, outf, str, res;
  inf := Concatenation(CTMP, "_v_in.txt"); outf := Concatenation(CTMP, "_v_out.txt");
  PrintTo(inf, m, " 1 -1\n", JoinStringsWithSeparator(List(col, String), " "), "\n");
  Exec(Concatenation(CBIN, " < ", inf, " > ", outf));
  str := StringFile(outf);
  return Int(SplitString(str, "\n")[1]);
end;

AGLs := [];
bad := 0; tot := 0; big := 0; notin := 0;
for i in Filtered([0 .. Length(TYPEDATA) - 1], x -> x mod STEP = 0) do
  r := TYPEDATA[i + 1];
  n := 2^r.m;
  if not IsBound(AGLs[r.m]) then AGLs[r.m] := MakeAGL(r.m); fi;
  G := AGLs[r.m];
  if not IsSubgroup(G, Group(List(r.gg, PermList))) then notin := notin + 1; continue; fi;
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  for t in [1..NREP] do
    nc := Random([2..4]);
    chi := List([1..k], j -> Random([1..nc]));
    S := StabOfColoring(G, orbs, chi);
    col := ListWithIdenticalEntries(n, 0);
    for j in [1..k] do for x in orbs[j] do col[x] := chi[j]; od; od;
    cnt := CountOne(r.m, col);
    tot := tot + 1;
    if Size(S) <> cnt then bad := bad + 1; Print("불일치 i=", i, " chi=", chi, " GAP ", Size(S), " C ", cnt, "\n"); fi;
    if cnt > Size(K) then big := big + 1; fi;
  od;
od;
Print("검증: 색칠 ", tot, "개(그 가운데 안정화군 > K 인 것 ", big, "개), 불일치 ", bad, "개; Γ 가 AGL(m,2) 안에 안 드는 유형 ", notin, "개\n");
