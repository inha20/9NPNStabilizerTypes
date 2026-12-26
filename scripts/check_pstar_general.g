# scripts/check_pstar_general.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_pstar_setstab.g 의 확장이다. 명제 P*(노트 3절 "일반 n (7)" (파)의 (14))를 "닫힌 A" 전부가 아니라 다음 A 들에서 검사한다.
#   (가) 점 집합 T 의 GL(m,2) 안정화군 A1 (MM = 5 이면 크기 0..SMAXT 의 모든 동치류 가운데 |A1| <= ASIZE 이고 0 이 아닌 고정 벡터가 없는 것), 그리고
#   (나) 그 A1 의 부분군 가운데 닫힌 것 H 전부(|H| >= HMIN, 0 이 아닌 고정 벡터 없음, GL(m,2) 안에서 켤레인 것은 한 번만): 여러 색의 A_mu 가 이렇게 나온다.
#   (다) EXTRA_A1(목록 [이름, 군]) 또는 EXTRA_FUNC(GG)(그 목록을 돌려주는 함수)가 있으면 그 군들도 (가)처럼 A1 으로 쓴다(위수가 A1CAP 이하인 것만; m = 6 의 이차형식 등 기하적인 군).
# 각 닫힌 A 에서 A 의 부분군 켤레류 K 마다: 0 이 아닌 고정 벡터 없음, N_A(K) = K, K 의 궤도를 모두 제자리에 두는 A 의 원소가 K 뿐(닫힘)을 거르고
# K-궤도의 합집합 W 로 Stab_A(W) = K 인 것이 있는지 본다(먼저 무작위 80개, 그다음 전수; 궤도 수가 RMAX 를 넘으면 표본만).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'MM := 5; ASIZE := 4000; Read("scripts/check_pstar_general.g");' < /dev/null
# 줄 형식: "PSTAR 이름 |A|=.. |K|=.. 궤도수=.. 궤도 [..] W존재=true|false|표본만", W 가 없으면 "PSTAR_FAIL ..." 을 더 적는다(반례 후보). 끝에 합계.
# TESTFUNC(H, 이름)이 정의되어 있으면 각 닫힌 H 에서 PStarAll 대신 그것을 부른다(scripts/check_d1_fixed_point_free.g 가 쓴다).
# 한계: 닫힌 A 전부가 아니라 위 (가)–(다)에서 나온 것만 본다. A1 이 큰 군(|A1| > ASIZE)에서만 나오는 닫힌 군은 못 본다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
Read("scripts/type_driven_absent.g");
if not IsBound(MM) then MM := 5; fi;
if not IsBound(ASIZE) then ASIZE := 4000; fi;
if not IsBound(SMAXT) then SMAXT := 15; fi;
if not IsBound(RMAX) then RMAX := 16; fi;
if not IsBound(HMIN) then HMIN := 6; fi;
if not IsBound(SKIPSET) then SKIPSET := false; fi;
if not IsBound(A1CAP) then A1CAP := 10^9; fi;
GG := GroupsOfM(MM);
PP := GG.P;
nn2 := 2^MM;
Om := [2..nn2];
XorInt := function(a, b)
  local r, q;
  r := 0; q := 1;
  while a > 0 or b > 0 do
    if (a mod 2) <> (b mod 2) then r := r + q; fi;
    a := QuoInt(a, 2); b := QuoInt(b, 2); q := q * 2;
  od;
  return r;
end;
NrColl := function(T)
  local c, i, j, z;
  c := 0;
  for i in [1..Length(T)] do
    for j in [i+1..Length(T)] do
      z := XorInt(T[i]-1, T[j]-1) + 1;
      if z > T[j] and z in T then c := c + 1; fi;
    od;
  od;
  return c;
end;
SetClasses := function(maxs)
  local res, cur, s, buckets, tp, T, St, o, x, T2, St2, inv, pos;
  res := [[[], PP]];
  cur := [[[], PP]];
  for s in [1..maxs] do
    buckets := [];
    for tp in cur do
      T := tp[1]; St := tp[2];
      for o in Orbits(St, Difference(Om, T)) do
        x := o[1];
        T2 := Set(Concatenation(T, [x]));
        St2 := Stabilizer(PP, T2, OnSets);
        inv := [Size(St2), SortedList(List(Orbits(St2, Om), Length)), NrColl(T2)];
        pos := PositionProperty(buckets, b -> b[1] = inv);
        if pos = fail then
          Add(buckets, [inv, [[T2, St2]]]);
        elif not ForAny(buckets[pos][2], t -> RepresentativeAction(PP, t[1], T2, OnSets) <> fail) then
          Add(buckets[pos][2], [T2, St2]);
        fi;
      od;
    od;
    cur := Concatenation(List(buckets, b -> b[2]));
    Append(res, cur);
  od;
  return res;
end;
HasFixedVec := function(H)
  return ForAny(Orbits(H, Om), o -> Length(o) = 1);
end;
FindW := function(A, K, orbsK)
  local kp, szK, mask, i, W, total, tries;
  kp := Length(orbsK);
  szK := Size(K);
  total := 2^kp;
  for tries in [1..Minimum(80, total)] do
    mask := Random(0, total - 1);
    W := [];
    for i in [1..kp] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbsK[i]); fi; od;
    if Size(Stabilizer(A, Set(W), OnSets)) = szK then return true; fi;
  od;
  if kp > RMAX then return "표본만"; fi;
  for mask in [0..total - 1] do
    W := [];
    for i in [1..kp] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbsK[i]); fi; od;
    if Size(Stabilizer(A, Set(W), OnSets)) = szK then return true; fi;
  od;
  return false;
end;
nAmb := 0; nK := 0; nFail := 0; nSample := 0;
PStarAll := function(A, tag)
  local cc, c, K, orbsK, S, o, res, cnt;
  cc := ConjugacyClassesSubgroups(A);
  cnt := 0;
  for c in cc do
    K := Representative(c);
    if Size(K) = Size(A) or Size(K) = 1 then continue; fi;
    orbsK := List(Orbits(K, Om), Set);
    if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
    if Size(Normalizer(A, K)) <> Size(K) then continue; fi;
    S := A;
    for o in orbsK do S := Stabilizer(S, o, OnSets); od;
    if Size(S) <> Size(K) then continue; fi;
    res := FindW(A, K, orbsK);
    cnt := cnt + 1; nK := nK + 1;
    if res = "표본만" then nSample := nSample + 1; fi;
    Print("PSTAR ", tag, " |A|=", Size(A), " |K|=", Size(K), " 궤도수=", Length(orbsK), " 궤도 ", List(orbsK, Length), " W존재=", res, "\n");
    if res = false then
      nFail := nFail + 1;
      Print("PSTAR_FAIL ", tag, " |A|=", Size(A), " |K|=", Size(K), " 궤도 ", List(orbsK, Length), " A의 궤도 ", List(Orbits(A, Om), Length), "\n");
    fi;
  od;
  return [Length(cc), cnt];
end;
seen := [];
NewAmbient := function(H)
  local inv, pos;
  inv := [Size(H), SortedList(List(Orbits(H, Om), Length)), SortedList(List(Elements(H), g -> [Order(g), nn2 - NrMovedPoints(g)]))];
  pos := PositionProperty(seen, s -> s[1] = inv);
  if pos <> fail then
    if ForAny(seen[pos][2], H2 -> IsConjugate(PP, H, H2)) then return false; fi;
    Add(seen[pos][2], H);
  else
    Add(seen, [inv, [H]]);
  fi;
  return true;
end;
RunAmbient1 := function(A1, tag)
  local ccA1, c, H, S, o, ts, r, nloc;
  if HasFixedVec(A1) then return; fi;
  ts := Runtime();
  ccA1 := ConjugacyClassesSubgroups(A1);
  nloc := 0;
  for c in ccA1 do
    H := Representative(c);
    if Size(H) < HMIN then continue; fi;
    if HasFixedVec(H) then continue; fi;
    S := A1;
    for o in Orbits(H, Om) do S := Stabilizer(S, Set(o), OnSets); od;
    if Size(S) <> Size(H) then continue; fi;
    if not NewAmbient(H) then continue; fi;
    nAmb := nAmb + 1; nloc := nloc + 1;
    if IsBound(TESTFUNC) then
      r := TESTFUNC(H, Concatenation(tag, "/|H|=", String(Size(H))));
    else
      r := PStarAll(H, Concatenation(tag, "/|H|=", String(Size(H))));
    fi;
  od;
  Print("# ", tag, " |A1|=", Size(A1), " 궤도 ", List(Orbits(A1, Om), Length), " 부분군 류 ", Length(ccA1), " 새로 시험한 닫힌 H ", nloc, "개 (", Int((Runtime() - ts) / 1000), "초)\n");
end;
Reset(GlobalMersenneTwister, 1);
t0 := Runtime();
if not SKIPSET then
  classes := SetClasses(SMAXT);
  Print("# M=", MM, " 점 집합의 GL 동치류(크기 0..", SMAXT, ") ", Length(classes), "개 (", Int((Runtime() - t0) / 1000), "초)\n");
  for idx in [1..Length(classes)] do
    A1 := classes[idx][2];
    if IsBound(ALOW) and Size(A1) <= ALOW then continue; fi;
    if Size(A1) > ASIZE or Size(A1) < HMIN then continue; fi;
    RunAmbient1(A1, Concatenation("T", String(idx), "(", String(Length(classes[idx][1])), ")"));
  od;
fi;
if IsBound(EXTRA_FUNC) then
  EXTRA_A1 := EXTRA_FUNC(GG);
  SortBy(EXTRA_A1, e -> Size(e[2]));
fi;
if IsBound(EXTRA_A1) then
  for e in EXTRA_A1 do
    if Size(e[2]) > A1CAP then Print("# 건너뜀 ", e[1], " |A1|=", Size(e[2]), "\n"); continue; fi;
    RunAmbient1(e[2], e[1]);
  od;
fi;
Print("# 합계 M=", MM, ": 시험한 닫힌 A ", nAmb, "개, 시험한 K ", nK, "개, W 없음 ", nFail, "개, 표본만 ", nSample, "개 (", Int((Runtime() - t0) / 1000), "초)\n");
if not IsBound(NOQUIT) then QUIT_GAP(0); fi;
