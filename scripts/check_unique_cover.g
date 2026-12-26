# scripts/check_unique_cover.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_unique_cover.g");' < /dev/null   (typedata_m5_n7.g, typedata_m5_aplus.g 도 같은 꼴; 시드 기본값 20261226, 정칙 색칠은 유형마다 최대 60개)
# 판정: S = Stab_Γ(chi0) > K 인 정칙 D-색칠마다 K 에서 S 까지의 닫힌 군들(IntermediateSubgroups 중 닫힌 것과 S)의 극소원소(닫힌 덮개)를 센다. 덮개가 S 하나이면 atom, S 아닌 것 하나이면 ucover, 둘 이상이면 multi.
#   일반화 원자 보조정리(노트 명제 Q(b')): 닫힌 덮개가 하나뿐이면 Stab_S(o) = K 인 K-궤도 o 가 있다. atom, ucover 인데 좋은 o 가 없으면 위반(나와서는 안 된다).
# 일반화 원자 보조정리 시험: K 가 [K, S] 의 닫힌 군 사이에서 "덮개가 하나뿐"(= 닫힌 군들의 격자에서 meet-기약)이면
# 좋은 o*(Stab_S(o*) = K) 가 있다. 근거: K = ∩_o Stab_S(o) 이고 각 Stab_S(o) 는 닫힌 군이다.
# 출력: U i m |K| k D c nrep exh S=K:a S>K:b atom:x ucover:y multi:z ucoverBad:u multiGood:g multiBad:v skip:s minS minCats(최소 |S| 색칠의 분류) minAnyGood

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(DATAFILE) then Error("DATAFILE"); fi;
if not IsBound(LIMIT) then LIMIT := 70000; fi;
if not IsBound(MAXREP) then MAXREP := 60; fi;
if not IsBound(TRIES) then TRIES := 4000; fi;
if not IsBound(SEED) then SEED := 20261226; fi;
if not IsBound(IDXMAX) then IDXMAX := 3000; fi;
Read(DATAFILE);
if not IsBound(FROM) then FROM := 0; fi;
if not IsBound(TO) then TO := Length(TYPEDATA) - 1; fi;
Reset(GlobalMersenneTwister, SEED);

When := function(c, a, b) if c then return a; else return b; fi; end;

StabTrivialCol := function(Nt, chi)
  local H, c, S;
  H := Nt;
  for c in Set(chi) do
    S := Filtered([1..Length(chi)], i -> chi[i] = c);
    H := Stabilizer(H, S, OnSets);
    if Size(H) = 1 then return true; fi;
  od;
  return Size(H) = 1;
end;

RegularReps := function(Nt, k, d)
  local sz, res, os, o, chi, t, all;
  sz := Size(Nt);
  res := [];
  if d^k <= LIMIT then
    if d = 2 then
      os := Orbits(Nt, Combinations([1..k]), OnSets);
      for o in os do
        if Length(o) = sz then Add(res, List([1..k], i -> When(i in o[1], 2, 1))); fi;
      od;
    else
      os := Orbits(Nt, Tuples([1..d], k), Permuted);
      for o in os do
        if Length(o) = sz then Add(res, o[1]); fi;
      od;
    fi;
    all := Length(res);
    if all > MAXREP then res := List(Set(List([1..MAXREP], i -> Random([1..all]))), i -> res[i]); fi;
    return rec(reps := res, exhaustive := (all <= MAXREP), total := all);
  fi;
  for t in [1..TRIES] do
    chi := List([1..k], i -> Random([1..d]));
    if StabTrivialCol(Nt, chi) then
      Add(res, chi);
      if Length(res) >= MAXREP then break; fi;
    fi;
  od;
  return rec(reps := res, exhaustive := false, total := Length(res));
end;

StabOfColoring := function(G, orbs, chi, ksz)
  local H, c, idx;
  H := G;
  for c in Set(chi) do
    idx := Filtered([1..Length(chi)], j -> chi[j] = c);
    H := Stabilizer(H, Union(orbs{idx}), OnSets);
    if Size(H) = ksz then return H; fi;
  od;
  return H;
end;

# S 안에서 H 의 닫힘(= H 의 모든 궤도를 고정하는 S 의 원소 전체)
ClosureInS := function(S, H, n)
  local T, B;
  T := S;
  for B in Orbits(H, [1..n]) do
    T := Stabilizer(T, Set(B), OnSets);
    if Size(T) = Size(H) then return T; fi;
  od;
  return T;
end;

# 분류: S>K 인 색칠마다 닫힌 군 H (K < H < S) 를 모으고 S 자신을 더해 극소원소(= K 의 닫힌 덮개)의 수를 센다.
CoverInfo := function(S, K, n)
  local inter, closed, cl, mins, H;
  if Size(S) / Size(K) > IDXMAX then return fail; fi;
  inter := IntermediateSubgroups(S, K);
  closed := Filtered(inter.subgroups, H -> Size(ClosureInS(S, H, n)) = Size(H));
  cl := Concatenation(closed, [S]);
  mins := Filtered(cl, H -> not ForAny(cl, H2 -> Size(H2) < Size(H) and IsSubgroup(H, H2)));
  return rec(ncl := Length(closed), nmin := Length(mins), minSizes := Set(List(mins, Size)));
end;

AnalyzeType := function(r)
  local n, G, K, ksz, N, orbs, Nt, k, d, RR, chi, S, j, Jp, goodAny, ci, cat, cnt, minList, minS, rec1, ucBad, mGood, mBad, nSK, nSgt, nSkip,
        nAtom, nUc, nMulti, minCats, minAny, badInfo;
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  ksz := Size(K);
  if ksz = 1 then N := G; else N := Normalizer(G, K); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  d := r.D;
  RR := RegularReps(Nt, k, d);
  nSK := 0; nSgt := 0; nSkip := 0; nAtom := 0; nUc := 0; nMulti := 0; ucBad := 0; mGood := 0; mBad := 0;
  minList := []; badInfo := [];
  for chi in RR.reps do
    S := StabOfColoring(G, orbs, chi, ksz);
    if Size(S) = ksz then nSK := nSK + 1; continue; fi;
    nSgt := nSgt + 1;
    goodAny := false;
    for j in [1..k] do
      Jp := Stabilizer(S, orbs[j], OnSets);
      if Size(Jp) = ksz then goodAny := true; break; fi;
    od;
    ci := CoverInfo(S, K, n);
    if ci = fail then nSkip := nSkip + 1; Add(minList, rec(sz := Size(S), cat := "skip", good := goodAny)); continue; fi;
    if ci.nmin = 1 then
      if ci.ncl = 0 then cat := "atom"; nAtom := nAtom + 1; else cat := "ucover"; nUc := nUc + 1; fi;
      if not goodAny then ucBad := ucBad + 1; fi;
    else
      cat := "multi"; nMulti := nMulti + 1;
      if goodAny then mGood := mGood + 1; else mBad := mBad + 1; Add(badInfo, [Size(S), ci.nmin, ci.minSizes, ci.ncl]); fi;
    fi;
    Add(minList, rec(sz := Size(S), cat := cat, good := goodAny));
  od;
  if Length(minList) > 0 then
    minS := Minimum(List(minList, x -> x.sz));
    rec1 := Filtered(minList, x -> x.sz = minS);
    minCats := Set(List(rec1, x -> x.cat));
    minAny := ForAny(rec1, x -> x.good);
  else
    minS := infinity; minCats := []; minAny := fail;
  fi;
  return rec(i := r.i, m := r.m, ksz := ksz, k := k, D := d, c := r.c, nrep := Length(RR.reps), exh := RR.exhaustive,
             nSK := nSK, nSgt := nSgt, nAtom := nAtom, nUc := nUc, nMulti := nMulti, ucBad := ucBad, mGood := mGood, mBad := mBad,
             nSkip := nSkip, minS := minS, minCats := minCats, minAny := minAny, badInfo := badInfo);
end;

cnt := rec(n := 0, withAtom := 0, withUc := 0, withMulti := 0, withSK := 0, explained := 0, explainedCD1 := 0, cd1 := 0, notExplCD1 := [],
           ucBad := 0, multiBadTypes := [], minCatMulti := 0, minCatUc := 0, minAnyF := 0, skipAny := 0);
t0 := Runtime();
for ii in [FROM..TO] do
  rr := TYPEDATA[ii + 1];
  if rr.D < 2 then continue; fi;
  x := AnalyzeType(rr);
  cnt.n := cnt.n + 1;
  if x.nSK > 0 then cnt.withSK := cnt.withSK + 1; fi;
  if x.nAtom > 0 then cnt.withAtom := cnt.withAtom + 1; fi;
  if x.nUc > 0 then cnt.withUc := cnt.withUc + 1; fi;
  if x.nMulti > 0 then cnt.withMulti := cnt.withMulti + 1; fi;
  if x.nSkip > 0 then cnt.skipAny := cnt.skipAny + 1; fi;
  if x.nSK > 0 or x.nAtom > 0 or x.nUc > 0 then cnt.explained := cnt.explained + 1; fi;
  if x.c = x.D + 1 then
    cnt.cd1 := cnt.cd1 + 1;
    if x.nAtom > 0 or x.nUc > 0 then cnt.explainedCD1 := cnt.explainedCD1 + 1;
    else Add(cnt.notExplCD1, x.i); fi;
  fi;
  if x.ucBad > 0 then cnt.ucBad := cnt.ucBad + 1; fi;
  if x.mBad > 0 then Add(cnt.multiBadTypes, x.i); fi;
  if "multi" in x.minCats then cnt.minCatMulti := cnt.minCatMulti + 1; fi;
  if "ucover" in x.minCats then cnt.minCatUc := cnt.minCatUc + 1; fi;
  if x.minAny = false then cnt.minAnyF := cnt.minAnyF + 1; fi;
  if x.nSgt > 0 then
    Print("U ", x.i, " m", x.m, " |K|=", x.ksz, " k=", x.k, " D", x.D, " c", x.c, " nrep=", x.nrep, " exh=", x.exh,
          " S=K:", x.nSK, " S>K:", x.nSgt, " atom:", x.nAtom, " ucover:", x.nUc, " multi:", x.nMulti, " ucoverBad:", x.ucBad,
          " multiGood:", x.mGood, " multiBad:", x.mBad, " skip:", x.nSkip, " minS=", x.minS, " minCats=", x.minCats, " minAnyGood=", x.minAny, "\n");
    if x.mBad > 0 then Print("  bad(|S|, #minCover, coverSizes, #closedInter): ", x.badInfo, "\n"); fi;
  fi;
od;
Print("# 요약: S>K 정칙 색칠이 있는 유형만 위에 적었다. 유형(D>=2) ", cnt.n, "; S=K 인 정칙 색칠이 있는 유형 ", cnt.withSK,
      "; 원자 S 가 있는 유형 ", cnt.withAtom, "; 원자는 아니지만 덮개가 하나뿐인(ucover) 색칠이 있는 유형 ", cnt.withUc,
      "; 덮개 둘 이상(multi) 색칠이 있는 유형 ", cnt.withMulti, "; (S=K 또는 atom 또는 ucover) 색칠이 있는 유형 ", cnt.explained,
      "; c=D+1 유형 ", cnt.cd1, " 가운데 atom 또는 ucover 로 설명되는 것 ", cnt.explainedCD1, ", 안 되는 것 ", cnt.notExplCD1,
      "; ucover 인데 좋은 o* 가 없는 색칠이 있는 유형(일반화 보조정리 위반) ", cnt.ucBad,
      "; multi 이면서 좋은 o* 가 없는 색칠이 있는 유형 ", cnt.multiBadTypes,
      "; 최소 |S| 색칠에 ucover 가 있는 유형 ", cnt.minCatUc, ", multi 가 있는 유형 ", cnt.minCatMulti, ", 최소 |S| 색칠 모두에 좋은 o* 가 없는 유형 ", cnt.minAnyF,
      "; 판정 생략 있는 유형 ", cnt.skipAny, "; 시간 ", Int((Runtime() - t0) / 1000), "초\n");
QUIT;
