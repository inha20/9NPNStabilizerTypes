# scripts/check_multi_marker.g
# 노트 3절 "일반 n (7)" (파): 단일 표식이 안 되는 정칙 D-색칠 chi0 에서 한 색 부류 안의 K-궤도 여럿을 묶어 새 색으로 바꾸면 되는지 센다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. chi0 가 Ñ-정칙 D-색칠이고 S = Stab_Γ(chi0) > K 라 하자. 한 색 부류 안의 K-궤도의 합집합 U'(부류 전체가 아닌 것)를 새 색으로 바꾼 색칠의 안정화군은 Stab_S(U') 이다
#   (U' 가 한 색 부류 안에 있을 때). U' 가 궤도 하나이면 (차)의 단일 표식이다. 이 스크립트는 단일 표식이 없는 chi0 마다 크기 2 이상의 U' 를 시험한다.
# 출력: 단일 표식이 없는 chi0 마다 한 줄(i = 유형 번호, chi0, |S|/|K|, 묶음이 되는지)과 마지막에 요약
#   (S>K 인 chi0 의 수, 단일 표식이 없는 것, 다중 묶음으로 해결되는 것, 다중으로도 안 되는 것과 그 유형 수).
#
# 사용 (저장소 맨 위 폴더에서; 입력 typedata_*.g 는 scripts/dump_to_gap_data.py 로 만든다):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_multi_marker.g");' < /dev/null
#   선택: FROM := a; TO := b;  LIMIT := 70000;  MAXREP := 100;  TRIES := 4000;  SEED := 20261226;  MAXCLASS := 12 (색 부류의 궤도 수가 이보다 크면 다중 시험을 건너뛴다)
# 한계: chi0 는 표본이다(유형마다 최대 MAXREP 개). 안정화군은 GAP 의 Stabilizer 에 기댄다.

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(DATAFILE) then Error("DATAFILE"); fi;
if not IsBound(LIMIT) then LIMIT := 70000; fi;
if not IsBound(MAXREP) then MAXREP := 100; fi;
if not IsBound(TRIES) then TRIES := 4000; fi;
if not IsBound(SEED) then SEED := 20261226; fi;
if not IsBound(MAXCLASS) then MAXCLASS := 12; fi;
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
    H := Stabilizer(H, Set(Union(orbs{idx})), OnSets);
    if Size(H) = ksz then return H; fi;
  od;
  return H;
end;

cnt := rec(n := 0, chi0 := 0, noSingle := 0, noSingleFixedByMulti := 0, noMulti := 0, noMultiSkipped := 0, typesNoSingle := 0, typesNoMulti := 0);
t0 := Runtime();
for ii in [FROM..TO] do
  r := TYPEDATA[ii + 1];
  if r.D < 2 then continue; fi;
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  ksz := Size(K);
  if ksz = 1 then N := G; else N := Normalizer(G, K); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  RR := RegularReps(Nt, k, r.D);
  tNoSingle := 0; tNoMulti := 0;
  for chi in RR.reps do
    S := StabOfColoring(G, orbs, chi, ksz);
    if Size(S) = ksz then continue; fi;
    cnt.chi0 := cnt.chi0 + 1;
    # 단일
    single := false;
    for j in [1..k] do
      if Size(Stabilizer(S, orbs[j], OnSets)) = ksz then single := true; break; fi;
    od;
    if single then continue; fi;
    cnt.noSingle := cnt.noSingle + 1; tNoSingle := tNoSingle + 1;
    # 다중: 한 색 부류 안에서 부분집합(크기 2 이상, 부류 전체는 제외)
    found := false; skipped := false; bestSize := 0;
    for col in Set(chi) do
      cls := Filtered([1..k], j -> chi[j] = col);
      if Length(cls) > MAXCLASS then skipped := true; continue; fi;
      for sz in [2..Length(cls) - 1] do
        for sub in Combinations(cls, sz) do
          if Size(Stabilizer(S, Set(Union(orbs{sub})), OnSets)) = ksz then found := true; bestSize := sz; break; fi;
        od;
        if found then break; fi;
      od;
      if found then break; fi;
    od;
    if found then
      cnt.noSingleFixedByMulti := cnt.noSingleFixedByMulti + 1;
      Print("  i=", r.i, " chi0=", chi, " |S|/|K|=", Size(S) / ksz, ": 단일은 없고 궤도 ", bestSize, "개 묶음이 된다\n");
    else
      cnt.noMulti := cnt.noMulti + 1; tNoMulti := tNoMulti + 1;
      if skipped then cnt.noMultiSkipped := cnt.noMultiSkipped + 1; fi;
      Print("  i=", r.i, " chi0=", chi, " |S|/|K|=", Size(S) / ksz, ": 단일도 다중도 없다", When(skipped, " (큰 부류 생략)", ""), "\n");
    fi;
  od;
  if tNoSingle > 0 then cnt.typesNoSingle := cnt.typesNoSingle + 1; fi;
  if tNoMulti > 0 then cnt.typesNoMulti := cnt.typesNoMulti + 1; fi;
od;
Print("# 요약: S>K 인 chi0 ", cnt.chi0, "개 가운데 단일 표식이 없는 것 ", cnt.noSingle, " (그 유형 ", cnt.typesNoSingle, "개); 그 가운데 다중 묶음으로 해결되는 것 ", cnt.noSingleFixedByMulti,
      ", 다중으로도 안 되는 것 ", cnt.noMulti, " (그 유형 ", cnt.typesNoMulti, "개; 부류가 커서 일부 생략한 것 ", cnt.noMultiSkipped, "); 시간 ", Int((Runtime() - t0) / 1000), "초\n");
QUIT;
