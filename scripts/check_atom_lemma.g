# scripts/check_atom_lemma.g
# 노트 3절 "일반 n (7)" (파)의 명제 Q(b)(원자 보조정리)를 유형마다 시험하고 "최소 |S| 색칠" 규칙을 점검한다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. 유형 (Γ, K), N = N_Γ(K), Ñ = N/K 가 K-궤도의 집합 𝒪(k 개)에 작용하고 D 는 그 작용의 구별수이다.
#   chi0 : 𝒪 의 D-색칠로 Ñ 안정자가 자명한 것(정칙 색칠), S := Stab_Γ(chi0).  K <= S 이고 N_S(K) = K 이다.
#   S 가 원자이다 : K < H < S 인 닫힌 H(자기 궤도를 모두 고정하는 Γ 의 원소 전체와 같은 군)가 없다.
#   좋은 o* : K-궤도 o* 로 Stab_S(o*) = K 인 것. 그러면 chi0 에서 o* 만 새 색으로 바꾼 (D+1)-색칠의 안정화군이 K 이므로 c <= D+1 이다.
#   원자 보조정리 : S 가 원자이면 좋은 o* 가 있다. (S 가 모든 K-궤도를 고정하면 K 가 닫혀 있으므로 S = K 가 되어 모순이다.
#   그러므로 Stab_S(o*) 가 S 가 아닌 o* 가 있고, Stab_S(o*) 는 K 와 S 사이의 닫힌 군이므로 K 이다.)
# 출력 줄: A i m |K| k D c nrep 전수여부 S=K:개수 S>K:개수 atom:개수 atom&good:개수 good:개수 skip:개수 minS minAtom minAllGood minAnyGood
#   atom&good < atom 이면 보조정리 위반이다(나와서는 안 된다). minS 는 시험한 정칙 색칠 가운데 S>K 인 것의 |S| 최솟값(없으면 infinity),
#   minAtom, minAllGood, minAnyGood 은 |S| 가 최소인 색칠이 모두 원자인지, 모두 좋은 o* 를 갖는지, 어느 하나라도 좋은 o* 를 갖는지이다.
#   skip 은 |S|/|K| > IDXMAX 라서 원자 판정을 건너뛴 색칠의 수이다. 마지막에 요약.
#
# 사용 (저장소 맨 위 폴더에서; 입력 typedata_*.g 는 scripts/dump_to_gap_data.py 로 만든다):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_atom_lemma.g");' < /dev/null
#   선택: FROM := a; TO := b;  LIMIT := 70000;  MAXREP := 60;  TRIES := 4000;  SEED := 20261226;  IDXMAX := 3000
# 한계: 정칙 색칠은 D^k <= LIMIT 이면 모두 열거해 MAXREP 개를 무작위로(시드 고정) 뽑고, 아니면 무작위 색칠에서 모은다(전수가 아니면 nrep 뒤의 전수여부가 false).
#   정규화군, 궤도, 중간군은 GAP 의 Normalizer, Orbits, IntermediateSubgroups 에 기댄다. D 와 c 는 입력 파일의 값을 쓴다.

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

# 반환: "atom" / "notatom" / "skip" (S 가 너무 커서 생략)
AtomStatus := function(S, K, n)
  local inter, H;
  if Size(S) / Size(K) > IDXMAX then return "skip"; fi;
  inter := IntermediateSubgroups(S, K);
  for H in inter.subgroups do
    if Size(ClosureInS(S, H, n)) = Size(H) then return "notatom"; fi;
  od;
  return "atom";
end;

AnalyzeType := function(r)
  local n, G, K, ksz, N, orbs, Nt, k, d, RR, chi, S, j, Jp, st, anyE, goodList, nSK, nSgt, nAtom, nAtomGood, nGood, nSkip,
        minS, minList, minAtom, minGood, rec1, nAny;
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
  nSK := 0; nSgt := 0; nAtom := 0; nAtomGood := 0; nGood := 0; nSkip := 0;
  minS := infinity; minList := [];
  for chi in RR.reps do
    S := StabOfColoring(G, orbs, chi, ksz);
    if Size(S) = ksz then nSK := nSK + 1; continue; fi;
    nSgt := nSgt + 1;
    anyE := false;
    for j in [1..k] do
      Jp := Stabilizer(S, orbs[j], OnSets);
      if Size(Jp) = ksz then anyE := true; break; fi;
    od;
    if anyE then nGood := nGood + 1; fi;
    st := AtomStatus(S, K, n);
    if st = "atom" then nAtom := nAtom + 1; if anyE then nAtomGood := nAtomGood + 1; fi; fi;
    if st = "skip" then nSkip := nSkip + 1; fi;
    Add(minList, rec(sz := Size(S), atom := st, good := anyE));
  od;
  # 최소 |S| 규칙
  if Length(minList) > 0 then
    minS := Minimum(List(minList, x -> x.sz));
    rec1 := Filtered(minList, x -> x.sz = minS);
    minAtom := ForAll(rec1, x -> x.atom = "atom");
    minGood := ForAll(rec1, x -> x.good);
    nAny := ForAny(rec1, x -> x.good);
  else
    minAtom := fail; minGood := fail; nAny := fail;
  fi;
  return rec(i := r.i, m := r.m, ksz := ksz, k := k, D := d, c := r.c, nrep := Length(RR.reps), exh := RR.exhaustive,
             nSK := nSK, nSgt := nSgt, nAtom := nAtom, nAtomGood := nAtomGood, nGood := nGood, nSkip := nSkip,
             minS := minS, minAtom := minAtom, minGood := minGood, minAny := nAny);
end;

cnt := rec(n := 0, withAtom := 0, withAtomCD1 := 0, cd1 := 0, atomBad := 0, minAtomT := 0, minAtomF := 0, minGoodF := 0, minGoodAnyF := 0,
           noSgt := 0, skipAny := 0);
t0 := Runtime();
for ii in [FROM..TO] do
  rr := TYPEDATA[ii + 1];
  if rr.D < 2 then continue; fi;
  x := AnalyzeType(rr);
  cnt.n := cnt.n + 1;
  if x.nAtom > 0 then cnt.withAtom := cnt.withAtom + 1; fi;
  if x.c = x.D + 1 then
    cnt.cd1 := cnt.cd1 + 1;
    if x.nAtom > 0 then cnt.withAtomCD1 := cnt.withAtomCD1 + 1; fi;
  fi;
  if x.nAtomGood < x.nAtom then cnt.atomBad := cnt.atomBad + 1; fi;
  if x.nSgt = 0 then cnt.noSgt := cnt.noSgt + 1; fi;
  if x.nSkip > 0 then cnt.skipAny := cnt.skipAny + 1; fi;
  if x.minAtom = true then cnt.minAtomT := cnt.minAtomT + 1; fi;
  if x.minAtom = false then cnt.minAtomF := cnt.minAtomF + 1; fi;
  if x.minGood = false then cnt.minGoodF := cnt.minGoodF + 1; fi;
  if x.minAny = false then cnt.minGoodAnyF := cnt.minGoodAnyF + 1; fi;
  Print("A ", x.i, " m", x.m, " |K|=", x.ksz, " k=", x.k, " D", x.D, " c", x.c, " nrep=", x.nrep, " exh=", x.exh,
        " S=K:", x.nSK, " S>K:", x.nSgt, " atom:", x.nAtom, " atom&good:", x.nAtomGood, " good:", x.nGood, " skip:", x.nSkip,
        " minS=", x.minS, " minAtom=", x.minAtom, " minAllGood=", x.minGood, " minAnyGood=", x.minAny, "\n");
od;
Print("# 요약: 유형 ", cnt.n, "; 원자 S 인 정칙 D-색칠이 있는 유형 ", cnt.withAtom, "; 그 가운데 c = D+1 유형 ", cnt.withAtomCD1, "/", cnt.cd1,
      "; 원자인데 좋은 o* 가 없는 경우가 있는 유형(보조정리 위반) ", cnt.atomBad, "; S>K 인 색칠이 없는 유형(S=K 만) ", cnt.noSgt,
      "; 원자 판정 생략 있는 유형 ", cnt.skipAny, "; 최소 |S| 색칠이 모두 원자인 유형 ", cnt.minAtomT, ", 원자 아닌 최소가 있는 유형 ", cnt.minAtomF,
      "; 최소 |S| 색칠 중 좋은 o* 가 없는 것이 있는 유형 ", cnt.minGoodF, ", 최소 |S| 색칠 모두에 좋은 o* 가 없는 유형 ", cnt.minGoodAnyF,
      "; 시간 ", Int((Runtime() - t0) / 1000), "초\n");
QUIT;
