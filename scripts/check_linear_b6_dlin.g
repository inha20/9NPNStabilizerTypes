# scripts/check_linear_b6_dlin.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16)의 계산 5: GL(6,2)의 점에서 닫힌 군 표본(scripts/sample_linear_b6_closed.g)의 류 H마다, 그리고 그 쌍대 군 tau(H)(scripts/export_linear_b6_duals.g)마다
#   N_G(H)/H가 H의 점 궤도 위에서 갖는 구별수 D_lin을 센다(G = GL(6,2)를 PG(5,2)의 점 63개 위의 순열군으로 본다).
#   H가 점에서 닫혔으면 N_G(H)는 H-궤도 위에 H를 핵으로 하여 작용하므로 그 몫은 궤도 위에 충실하게 작용한다(Size(Action) = |N|/|H|로 점검한다).
#   D_lin = 1은 N_G(H) = H와 같다. D_lin은 구별 색칠(색칠의 안정자군이 자명한 색칠)이 있는 최소 색 수이다.
#   값은 [하한..상한]이다. c^k <= EXD이면 c색칠을 모두 훑어 하한이 정확해지고, 그보다 크면 무작위 EXR개만 보아 상한만 정확하다(scripts/check_linear_closed.g의 DistInfo와 같은 방법).
# 입력: SAMPLEFILE(CLASSGENS를 담는 표본 파일), DUALFILE(DUALGENS를 담는 쌍대 파일).
# 출력: 류마다 한 줄 "D6 류=i |H|=.. k=.. |N/H|=.. D(H)=lo..hi |N쌍대/쌍대|=.. D(쌍대)=lo..hi 점검=ok ms=..".
#   점검=ok는 두 쪽에서 |작용| = |N|/|H|이고 궤도 수가 같다는 뜻이다(아니면 "불일치").
# 옵션: SAMPLEFILE, DUALFILE(필수), FROMIDX, TOIDX(처리할 류 번호 범위; 기본 전부), ONLY(처리할 류 번호 목록), EXD(기본 70000), EXR(기본 3000), SEED(기본 20261228).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "SAMPLEFILE := \"b6_samples.g\"; DUALFILE := \"b6_duals.g\";" scripts/check_linear_b6_dlin.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(SAMPLEFILE) or not IsBound(DUALFILE) then Error("옵션 SAMPLEFILE과 DUALFILE이 필요하다"); fi;
if not IsBound(EXD) then EXD := 70000; fi;
if not IsBound(EXR) then EXR := 3000; fi;
if not IsBound(SEED) then SEED := 20261228; fi;
Reset(GlobalMersenneTwister, SEED);
F := GF(2);
vecs := NormedRowVectors(F^6);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(6, 2)), g -> Permutation(g, vecs, OnRight)));
Read(SAMPLEFILE);
Read(DUALFILE);
if Length(CLASSGENS) <> Length(DUALGENS) then Error("두 파일의 류 수가 다르다"); fi;

HasDistCol := function(Q, k, c)
  local tot, tr, f, stab, j, S, exh;
  exh := (c^k <= EXD);
  if exh then tot := c^k; else tot := EXR; fi;
  for tr in [0 .. tot - 1] do
    if exh then f := List([1 .. k], i -> (QuoInt(tr, c^(i - 1)) mod c) + 1);
    else f := List([1 .. k], i -> Random([1 .. c])); fi;
    stab := Q;
    for j in [1 .. c - 1] do
      S := Filtered([1 .. k], i -> f[i] = j);
      if Length(S) > 0 then stab := Stabilizer(stab, S, OnSets); fi;
      if Size(stab) = 1 then return [true, exh]; fi;
    od;
    if Size(stab) = 1 then return [true, exh]; fi;
  od;
  return [false, exh];
end;

DistInfo := function(Q0)
  local c, r, lo, exact, mv, Q, k;
  if Size(Q0) = 1 then return [1, 1]; fi;
  mv := MovedPoints(Q0);
  Q := Action(Q0, mv);
  k := Length(mv);
  lo := 2; exact := true;
  for c in [2 .. k] do
    r := HasDistCol(Q, k, c);
    if r[1] then
      if exact then return [c, c]; else return [lo, c]; fi;
    fi;
    if not r[2] then exact := false; else if exact then lo := c + 1; fi; fi;
  od;
  return [lo, k];
end;

OneSide := function(gens)
  local Hp, orbs, N, A, n;
  Hp := Group(Concatenation([()], List(gens, l -> PermList(l))));
  orbs := List(Orbits(Hp, [1 .. npts]), Set);
  N := Normalizer(G, Hp);
  n := Size(N) / Size(Hp);
  A := Action(N, orbs, OnSets);
  return rec(h := Size(Hp), k := Length(orbs), n := n, ok := (Size(A) = n), d := DistInfo(A));
end;

RangeStr := function(r)
  return Concatenation(String(r[1]), "..", String(r[2]));
end;

if not IsBound(FROMIDX) then FROMIDX := 1; fi;
if not IsBound(TOIDX) then TOIDX := Length(CLASSGENS); fi;
idxs := [FROMIDX .. TOIDX];
if IsBound(ONLY) then idxs := Filtered(ONLY, i -> i >= 1 and i <= Length(CLASSGENS)); fi;
for i in idxs do
  t0 := Runtime();
  rH := OneSide(CLASSGENS[i]);
  rD := OneSide(DUALGENS[i]);
  if rH.ok and rD.ok and rH.k = rD.k and rH.h = rD.h then chk := "ok"; else chk := "불일치"; fi;
  Print("D6 류=", i, " |H|=", rH.h, " k=", rH.k, " |N/H|=", rH.n, " D(H)=", RangeStr(rH.d),
        " |N쌍대/쌍대|=", rD.n, " D(쌍대)=", RangeStr(rD.d), " 점검=", chk, " ms=", Runtime() - t0, "\n");
od;
