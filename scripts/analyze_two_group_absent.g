# analyze_two_group_absent.g
# =========================
# P = V x| A (V = F_2^m 의 평행이동군, A <= GL(m,2) 닫힌 류) 가 2-군인 경우, 안 나타나는 유형 (A, K) 의 정규화군 몫
#   N~ = N_Gamma(K) / K   (K-궤도의 집합 O 위의 순열군)
# 의 구조를 m = 3, 4 에서 나열한다. 노트 3절 "일반 n (5)" 의 정리 E 에 따르면 P 가 2-군일 때
#   (A, K) 가 닫혔다 <=> N~ 가 O 위에 충실하다,   (A, K) 가 나타난다 <=> O 의 어떤 부분집합의 N~-안정화군이 자명하다(N~ 가 부분집합 위에 정칙 궤도를 가진다).
# 그러므로 2-군 P 의 안 나타나는 유형은 "O 위에 충실한 2-군 N~ 가 부분집합 위에 정칙 궤도를 갖지 않는다" 와 같은 순수한 군론 조건이다.
# 이 스크립트는 그 N~ 가 실제로 어떤 순열군인지를 센다. 안 나타남 판정은 scripts/type_driven_absent.g 의 CoverAbsent 를 그대로 쓰고,
# 거기에 더해 N~ 쪽 정의 그대로(부분집합의 N~-안정화군; 나타나는 쪽은 무작위 200개 시도, 안 나타나는 쪽은 k <= FULL_MAXK = 14 이면 전수)로도 판정해 어긋나면 Error 를 낸다.
#
# 출력 (한 줄 = 한 기록, 공백으로 나눔):
#   ABS m ci |A| |K| k [K-궤도 크기] |N~| [N~ 의 O 위 궤도 크기] 소군식별 [N~ 의 원소 위수별 개수] 전수확인 local=s
#     소군식별 = [위수, 번호] (SmallGroups; 위수 1024 이상이면 fail), 전수확인 = N~ 쪽 판정이 "정칙 부분집합이 있나"에 낸 답(안 나타남이면 false; 나타남이면 무작위 200개 안에 있으면 true; k > FULL_MAXK 인 안 나타남은 skip)
#     local=s [id] [궤도] crit=b : N~ 의 국소 장애물의 최소 크기 s(MinLocalObstruction 의 설명), 그 D 위에 "D 밖을 모두 고정하는 원소들"이 하는 작용의 소군 식별 [위수, 번호]와 궤도 길이,
#       그리고 그 작용에 지수 판정(IndexCriterion; 노트 3절 "일반 n (6)" 의 지수 보조정리)이 성립하는가(true/false/?). s = 4 이면 점 4개 위의 D_8 이다. s = k 이면 국소 원인이 없다.
#   SUM m  (|N~|, k, N~ 의 궤도 크기, 소군식별, s, 국소 작용의 소군식별, 국소 작용의 궤도, crit) 별 개수  ... (맨 끝 요약)
#
# 이 파일은 두 가지를 한다.
#   (1) RunTwoGroup(m, 류 번호 목록 또는 "all"): 닫힌 A 가운데 2-군인 것에서 안 나타나는 유형마다 위 출력(ABS, SUM)을 낸다. 명제 D(b) 때문에 2-군 P 에서는 N~ 만 보면 된다.
#   (2) RunAllAbsent(m, 류 번호 목록 또는 "all"): 모든 닫힌 A (2-군이 아닌 것 포함)에서 안 나타나는 유형마다 N~ 가 D_8 블록을 품는지, P 가 2-군인지, N~ 에 정칙 부분집합이 있는지를 센다
#       (출력 ABSALL, SUMALL; 아래 "모든 닫힌 A" 설명). CHECK_APPEARING := true; 를 먼저 하면 나타나는 닫힌 K 에도 D_8 블록이 없음을 확인한다(APPCHECK, APPCHECKSUM).
#
# 실행 (저장소 맨 위 폴더에서; SmallGroups 가 필요하다):
#   gap -q -o 4g -c 'Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); RunTwoGroup(2, "all"); RunTwoGroup(3, "all"); RunTwoGroup(4, "all"); QUIT;' < /dev/null
#       (m = 2, 3 은 몇 초, m = 4 는 코어 하나에서 30분 안팎(저장된 출력은 코어를 다른 작업과 나눠 40분 걸렸다). 나누어 돌리려면 RunTwoGroup(4, [21, 29, 30, 49, 51, 54, 80]) 처럼 류 번호를 준다. 번호는 세션마다 다를 수 있다.)
#   gap -q -o 4g -c 'CHECK_APPEARING := true; Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); RunAllAbsent(2, "all"); RunAllAbsent(3, "all"); QUIT;' < /dev/null
#       (m = 4 는 RunAllAbsent(4, "all") 이 코어 하나에서 CPU 시간 80분쯤이라 류 번호를 [1..108] 과 [109..137] 처럼 둘로 나누어 코어 둘에서 돌렸고 조각마다 52분과 56분(CPU 시간 39분과 43분) 걸렸다. 류 번호는 세션마다 다를 수 있다.)
# (류 번호 ci 는 세션마다 바뀔 수 있어 표시용이다.)
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

LoadPackage("smallgrp");
SizeScreen([100000, 24]);
if not IsBound(CHECK_APPEARING) then CHECK_APPEARING := false; fi;   # true 이면 RunAllAbsent 가 나타나는 닫힌 K 에도 D_8 블록이 없음을 확인한다(명제 D 의 점검)
if not IsBound(FULL_MAXK) then FULL_MAXK := 14; fi;     # k 가 이 이하이면 N~ 쪽 정의 그대로의 판정을 전수로 한다(무작위 200개 시도가 먼저)

# Y_j = S_(2^j) 의 Sylow 2-부분군(위수 2^(2^j - 1)) 이 부분집합 위에서 갖는 안정화군의 최소 위수 delta_j (j = 0..4).
# 값 1, 1, 2, 4, 16 은 scripts/check_sylow_power_set.g 가 센 것이다.
DELTA_Y := [1, 1, 2, 4, 16];

# 지수 보조정리(노트 3절 "일반 n (6)"): X <= Sym(D) 가 2-군이고 궤도 길이가 2^(j_1), ..., 2^(j_r) 이면 X 는 Q = Y_(j_1) x ... x Y_(j_r)(궤도마다 Sylow 2-부분군)
# 의 부분군과 켤레이고 모든 부분집합 S 에서 |Stab_X(S)| >= (prod delta_(j_i)) / [Q : X] 이다. 그래서 [Q : X] < prod delta_(j_i) 이면 X 에 정칙 부분집합이 없다.
# 돌려주는 값: true / false (판정이 성립하는가), j_i > 4 인 궤도가 있어 delta 를 모르면 "?".
IndexCriterion := function(X, k)
  local orbs, js, logQ, dQ, j, o;
  orbs := List(Orbits(X, [1..k]), Length);
  js := [];
  for o in orbs do
    j := LogInt(o, 2);
    if 2^j <> o then Error("2-군이 아님: 궤도 길이 ", o); fi;
    Add(js, j);
  od;
  if ForAny(js, j -> j > 4) then return "?"; fi;
  logQ := Sum(js, j -> 2^j - 1);
  dQ := Product(js, j -> DELTA_Y[j+1]);
  return 2^logQ / Size(X) < dQ;
end;

KListOfA := function(n2, Gamma, V, A)
  local ccA, cj, Kb, W, comps, Nrm, cls, Ks;
  ccA := ConjugacyClassesSubgroups(A);
  Ks := [];
  for cj in [1..Length(ccA)] do
    Kb := Representative(ccA[cj]);
    W := ClosureGroup(V, Kb);
    comps := ComplementClassesRepresentatives(W, V);
    if Length(comps) = 0 then continue; fi;
    Nrm := Normalizer(Gamma, W);
    cls := MergeByElements(n2, W, comps, GeneratorsOfGroup(Nrm));
    Append(Ks, List(Set(cls), j -> comps[j]));
  od;
  return Ks;
end;

# N~ 의 O 위 작용에서 정칙 부분집합이 있는가 (전수). Nt: O = [1..k] 위 순열군.
HasRegularSubset := function(Nt, k)
  local mask, S, total, tries;
  if Size(Nt) = 1 then return true; fi;
  total := 2^k;
  for tries in [1..200] do
    S := Filtered([1..k], i -> Random([0,1]) = 1);
    if Size(Stabilizer(Nt, S, OnSets)) = 1 then return true; fi;
  od;
  if k > 20 then return "skip"; fi;
  for mask in [0..total-1] do
    S := Filtered([1..k], i -> (QuoInt(mask, 2^(i-1)) mod 2) = 1);
    if Size(Stabilizer(Nt, S, OnSets)) = 1 then return true; fi;
  od;
  return false;
end;

# N~ 의 "국소 장애물": 부분집합 D (|D| = s) 마다 X = (O 밖의 점을 모두 고정하는 N~ 의 원소들) 이 D 위에 하는 작용이
# 정칙 부분집합을 갖지 않으면 N~ 도 정칙 부분집합을 갖지 않는다(S 를 D 위에서 잡으면 X 의 원소가 S 를 고정한다). 그런 D 의 최소 크기 s 를 낸다.
# s = k 이면 이런 국소 원인이 없다(전체가 한 덩어리). |D| = 4 에서 안정화군이 위수 8 이면 D 위의 D_8 이다(점 4개 위의 정칙 부분집합이 없는 2-군은 D_8 뿐).
# 돌려주는 값: [s, D 위 작용의 소군 식별 ([위수, 번호], 위수 1024 이상이면 fail), D 위 작용의 궤도 길이, 그 작용에 지수 판정(IndexCriterion)이 성립하는가]
MinLocalObstruction := function(Nt, k)
  local s, D, comp, X, act, r, idA;
  for s in [2..k] do
    for D in Combinations([1..k], s) do
      comp := Difference([1..k], D);
      X := Stabilizer(Nt, comp, OnTuples);
      if Size(X) = 1 then continue; fi;
      act := Action(X, D, OnPoints);
      r := HasRegularSubset(act, s);
      if r = false then
        idA := fail;
        if Size(act) < 1024 then idA := IdGroup(act); fi;
        return [s, idA, SortedList(List(Orbits(act, [1..s]), Length)), IndexCriterion(act, s)];
      fi;
    od;
  od;
  idA := fail;
  if Size(Nt) < 1024 then idA := IdGroup(Nt); fi;
  return [k, idA, SortedList(List(Orbits(Nt, [1..k]), Length)), IndexCriterion(Nt, k)];
end;

RunTwoGroup := function(m, cisArg)
  local cis, loc, n2, G, P, V, ccP, ci, A, orbsA, S, O, Gamma, Ks, K, orbsK, isClosed, isAbs, k, N, hom, Nt, lens, id, ordcnt, full, summary, key, sz, cnt;
  n2 := 2^m;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  Reset(GlobalMersenneTwister, 1);
  ccP := ConjugacyClassesSubgroups(P);
  summary := rec();
  if cisArg = "all" then cis := [1..Length(ccP)]; else cis := cisArg; fi;
  for ci in cis do
    A := Representative(ccP[ci]);
    sz := Size(A);
    if sz = 0 or (sz <> 1 and (sz mod 2 <> 0 or 2^LogInt(sz, 2) <> sz)) then continue; fi;   # 2-군만
    orbsA := List(Orbits(A, [2..n2]), Set);
    S := P;
    for O in orbsA do S := Stabilizer(S, O, OnSets); od;
    if Size(S) <> Size(A) then continue; fi;                                                    # 닫힌 A 만
    Gamma := ClosureGroup(V, A);
    Ks := KListOfA(n2, Gamma, V, A);
    for K in Ks do
      orbsK := OrbSets(K, n2);
      isClosed := ClosedInGroup(Gamma, K, orbsK);
      if not isClosed then continue; fi;
      isAbs := CoverAbsent(Gamma, K, orbsK, n2);
      if isAbs = fail then Error("CoverAbsent 미정"); fi;
      k := Length(orbsK);
      N := Normalizer(Gamma, K);
      hom := ActionHomomorphism(N, orbsK, OnSets);
      Nt := Image(hom);
      if Size(Nt) * Size(K) <> Size(N) then Error("N~ 가 O 위에 충실하지 않음(닫힘과 어긋남)"); fi;
      full := "skip";
      if (not isAbs) or k <= FULL_MAXK then
        full := HasRegularSubset(Nt, k);
        if full <> "skip" and full = isAbs then Error("안 나타남 판정이 어긋남(N~ 쪽): ci=", ci); fi;
      fi;
      if not isAbs then continue; fi;
      lens := SortedList(List(Orbits(Nt, [1..k]), Length));
      id := fail;
      if Size(Nt) < 1024 then id := IdGroup(Nt); fi;
      ordcnt := Collected(List(Elements(Nt), Order));
      loc := MinLocalObstruction(Nt, k);
      Print("ABS ", m, " ", ci, " ", Size(A), " ", Size(K), " ", k, " ", SortedList(List(orbsK, Length)), " ", Size(Nt), " ", lens, " ", id, " ", ordcnt, " ", full, " local=", loc[1], " ", loc[2], " ", loc[3], " crit=", loc[4], "\n");
      key := String([Size(Nt), k, lens, id, loc[1], loc[2], loc[3], loc[4]]);
      if not IsBound(summary.(key)) then summary.(key) := 0; fi;
      summary.(key) := summary.(key) + 1;
    od;
  od;
  for key in Set(RecNames(summary)) do
    Print("SUM ", m, " ", key, " 개수 ", summary.(key), "\n");
  od;
end;


# ---------------------------------------------------------------------------------------------------------------------
# 모든 닫힌 A (2-군이 아니어도)에 대해 안 나타나는 유형마다 N~ = N_Gamma(K)/K 가 점 4개 위의 D_8 블록을 품는지 센다.
# D_8 블록: O 의 4점 부분집합 D 로서, D 밖의 점을 모두 고정하는 N~ 의 원소들(X)이 D 위에 하는 작용의 상이 D_8 을 품는 것(상의 위수가 8 또는 24 = S_4).
# 같은 말로 N~ 의 부분군 J0 로서 D 위에서 D_8 로 작용하고 D 밖에서는 항등인 것이 있다(상의 D_8 의 원상).
# 그런 D 가 있으면 (닫힌) (A, K) 는 안 나타난다(모든 S 의 S ∩ D 가 D_8 의 항등원 아닌 원소에 고정되고, 그 원소의 J0 안 원상은 D 밖에서 항등이다).
# 2026-12-25 처음에는 상의 위수가 정확히 8 인 경우만 세었다(X 가 D 위에 S_4 로 작용하는 경우를 놓친다). 2-군 N~ 에서는 두 정의가 같다.
# 점검(선택): CHECK_APPEARING := true; 를 먼저 하면 "나타나는" 닫힌 K 에도 HasD8Block 을 구해, 하나라도 블록을 품으면 Error 를 낸다(명제 D 의 점검; CoverAbsent 는 블록과 무관한 독립 판정).
#       이때 류마다 APPCHECK m ci 개수, 맨 끝에 APPCHECKSUM 이 나온다.
# 출력: ABSALL m ci |A| |K| k [K-궤도] |N~| [N~ 의 궤도] D8블록(true/false) 2군여부 정칙부분집합(true/false/skip)
#       정칙부분집합 = N~ 가 O 위에서 정칙 부분집합을 갖는가(무작위 200개 시도, 못 찾으면 k <= FULL_MAXK 에서만 전수; 그 위는 skip)
#       SUMALL m  (D8블록, 2-군 P 여부, 정칙부분집합)별 개수
HasD8Block := function(Nt, k)
  local D, comp, X, act;
  if k < 4 then return false; fi;
  for D in Combinations([1..k], 4) do
    comp := Difference([1..k], D);
    X := Stabilizer(Nt, comp, OnTuples);
    if Size(X) < 8 then continue; fi;
    act := Action(X, D, OnPoints);
    if Size(act) mod 8 = 0 then return D; fi;
  od;
  return false;
end;

# N~ 의 정칙 부분집합 유무: 무작위 200개로 찾으면 true, 못 찾았고 k <= FULL_MAXK 이면 전수, 그 위는 "skip".
RegFlag := function(Nt, k)
  local tries, S, mask;
  if Size(Nt) = 1 then return true; fi;
  for tries in [1..200] do
    S := Filtered([1..k], i -> Random([0,1]) = 1);
    if Size(Stabilizer(Nt, S, OnSets)) = 1 then return true; fi;
  od;
  if k > FULL_MAXK then return "skip"; fi;
  for mask in [0..2^k-1] do
    S := Filtered([1..k], i -> (QuoInt(mask, 2^(i-1)) mod 2) = 1);
    if Size(Stabilizer(Nt, S, OnSets)) = 1 then return true; fi;
  od;
  return false;
end;

RunAllAbsent := function(m, cisArg)
  local cis, n2, G, P, V, ccP, ci, A, orbsA, S, O, Gamma, Ks, K, orbsK, isClosed, isAbs, k, N, hom, Nt, blk, reg, is2, summary, key, sz, nAbsA, nApp, nAppTot;
  n2 := 2^m;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  Reset(GlobalMersenneTwister, 1);
  ccP := ConjugacyClassesSubgroups(P);
  summary := rec(); nAppTot := 0;
  if cisArg = "all" then cis := [1..Length(ccP)]; else cis := cisArg; fi;
  for ci in cis do
    A := Representative(ccP[ci]);
    sz := Size(A);
    is2 := (2^LogInt(sz, 2) = sz);
    orbsA := List(Orbits(A, [2..n2]), Set);
    S := P;
    for O in orbsA do S := Stabilizer(S, O, OnSets); od;
    if Size(S) <> Size(A) then continue; fi;
    Gamma := ClosureGroup(V, A);
    Ks := KListOfA(n2, Gamma, V, A);
    nAbsA := 0; nApp := 0;
    for K in Ks do
      orbsK := OrbSets(K, n2);
      isClosed := ClosedInGroup(Gamma, K, orbsK);
      if not isClosed then continue; fi;
      isAbs := CoverAbsent(Gamma, K, orbsK, n2);
      if isAbs = fail then Error("CoverAbsent 미정"); fi;
      if (not isAbs) and not CHECK_APPEARING then continue; fi;
      k := Length(orbsK);
      N := Normalizer(Gamma, K);
      hom := ActionHomomorphism(N, orbsK, OnSets);
      Nt := Image(hom);
      if Size(Nt) * Size(K) <> Size(N) then Error("N~ 가 O 위에 충실하지 않음"); fi;
      blk := HasD8Block(Nt, k);
      if not isAbs then
        nApp := nApp + 1;
        if blk <> false then Error("나타나는 닫힌 K 가 D_8 블록을 품음: ci=", ci, " |K|=", Size(K), " k=", k); fi;
        continue;
      fi;
      nAbsA := nAbsA + 1;
      reg := RegFlag(Nt, k);
      Print("ABSALL ", m, " ", ci, " ", Size(A), " ", Size(K), " ", k, " ", SortedList(List(orbsK, Length)), " ", Size(Nt), " ",
            SortedList(List(Orbits(Nt, [1..k]), Length)), " ", blk <> false, " ", is2, " ", reg, "\n");
      key := String([blk <> false, is2, reg]);
      if not IsBound(summary.(key)) then summary.(key) := 0; fi;
      summary.(key) := summary.(key) + 1;
    od;
    if CHECK_APPEARING then Print("APPCHECK ", m, " ", ci, " 나타나는 닫힌 K ", nApp, "개에 D_8 블록 없음\n"); nAppTot := nAppTot + nApp; fi;
  od;
  for key in Set(RecNames(summary)) do
    Print("SUMALL ", m, " ", key, " 개수 ", summary.(key), "\n");
  od;
  if CHECK_APPEARING then Print("APPCHECKSUM ", m, " 나타나는 닫힌 K 합계 ", nAppTot, "개, D_8 블록을 품은 것 0개\n"); fi;
end;
