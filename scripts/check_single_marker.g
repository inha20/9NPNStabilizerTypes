# scripts/check_single_marker.g
# "구별 D-색칠에서 K-궤도 하나만 새 색으로 바꾸면 안정화군이 K 가 되는가"를 유형마다 정의대로 센다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경(노트 3절 "일반 n (7)"의 보조정리 J와 새 색 시험). 유형 (Γ, K), N = N_Γ(K), Ñ = N/K 가 K-궤도의 집합 𝒪 에 작용한다.
#   chi0 : 𝒪 의 D-색칠로 Ñ 안정자가 자명한 것(구별 D-색칠), S := Stab_Γ(chi0).  K <= S 이고 S ∩ N = K 이다(N_S(K) = K).
#   o*   : K-궤도 하나.  chi1 := chi0 에서 o* 만 새 색(D+1 번째)으로 바꾼 색칠.
#   Stab_Γ(chi1) = Stab_S(o*) =: J'   (chi0 는 o* 위에서 상수이고 새 색 부류가 o* 하나이므로).  J' >= K, N_J'(K) = K.
#   c <= D + 1 은 어떤 (chi0, o*) 에서 J' = K 이면 나온다.
# 이 스크립트가 세는 것(유형마다, chi0 마다, K-궤도 o* = K·x0 마다):
#   e    : |J'| = |K|                     (J' = K; 새 색 하나로 충분하다)
#   c1   : S_{x0} <= K  (x0 는 o* 의 한 점)   손으로 유도한 충분조건. c1 이면 J' <= K·S_{x0} <= K 이므로 e 이다(점검: c1 이고 e 아님이 0이어야 한다).
#   sub  : K 가 Stab_Γ(o*) 안에서 준정규(보조정리 J의 가정). sub 이면 K 가 J' 안에서도 준정규이고 N_J'(K) = K 이므로 J' = K 이다(점검: sub 이고 e 아님이 0이어야 한다).
#   S = K 인 chi0 는 모든 o* 에서 e 이다(그때는 D-색칠만으로 c = D).
# chi0 는 d = D 에서 Ñ 의 정칙 궤도의 대표이다. D^k <= LIMIT 이면 모두 열거해 MAXREP 개를 무작위로(시드 고정) 뽑고, 아니면 무작위 색칠을 시험해 모은다.
#
# 사용 (저장소 맨 위 폴더에서):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_single_marker.g"); QUIT;' < /dev/null
#   선택: FROM := a; TO := b;  LIMIT := 70000;  MAXREP := 60;  TRIES := 4000;  SEED := 20261226;  ONLYCD1 := true (c = D + 1 인 유형만)
# 출력 줄: M i m |A| |K| k |Ñ| D c nrep 열거여부 nSK nE nC1 | e 있는 chi0 비율 ... | 쌍 통계 | 판정
#   쌍 통계 = 시험한 (chi0, o*) 쌍의 수 tot, e, c1, sub, e∧¬sub, e∧¬c1∧¬sub, 점검 위반 (c1∧¬e), (sub∧¬e)
# 마지막에 요약.
# 한계: 정규화군과 K-궤도, 준정규 판정은 GAP 의 Normalizer, Orbits, IsSubnormal 에 기댄다. chi0 는 표본이다(전수가 아닌 유형은 열거여부가 false).

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(DATAFILE) then Error("DATAFILE 을 먼저 정한다"); fi;
if not IsBound(LIMIT) then LIMIT := 70000; fi;
if not IsBound(MAXREP) then MAXREP := 60; fi;
if not IsBound(TRIES) then TRIES := 4000; fi;
if not IsBound(SEED) then SEED := 20261226; fi;
if not IsBound(ONLYCD1) then ONLYCD1 := false; fi;
Read(DATAFILE);
if not IsBound(FROM) then FROM := 0; fi;
if not IsBound(TO) then TO := Length(TYPEDATA) - 1; fi;
Reset(GlobalMersenneTwister, SEED);

When := function(c, a, b) if c then return a; else return b; fi; end;

# Nt 안정자가 자명한 색칠인가 (색 부류마다 OnSets 안정자를 차례로 잡는다)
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

# d-색칠 가운데 Ñ 안정자가 자명한 것들의 대표(Ñ-동치 위에서). 반환 rec(reps, exhaustive, total)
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

# chi (K-궤도마다의 색) 의 Γ-안정화군 S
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

CheckOneMarker := function(r)
  local n, G, K, ksz, N, orbs, Nt, k, d, RR, chi, S, j, Jp, x0, e, c1, sub, subn, PG, ntot, ne, nc1, nsub, nesub, neonly,
        nviol1, nviol2, nSK, nE, nC1, anyE, anyC1, anyJ, anyNew, st, any_e_j, any_c1_j, sK, reps;
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  ksz := Size(K);
  if ksz <> r.Ksz then Error("|K| 불일치 i=", r.i); fi;
  if ksz = 1 then N := G; else N := Normalizer(G, K); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  if k <> r.k then Error("k 불일치 i=", r.i); fi;
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  d := r.D;
  PG := List(orbs, o -> Stabilizer(G, o, OnSets));
  subn := List([1..k], j -> IsSubnormal(PG[j], K));
  RR := RegularReps(Nt, k, d);
  ntot := 0; ne := 0; nc1 := 0; nsub := 0; nesub := 0; neonly := 0; nviol1 := 0; nviol2 := 0;
  nSK := 0; nE := 0; nC1 := 0;
  for chi in RR.reps do
    S := StabOfColoring(G, orbs, chi, ksz);
    sK := (Size(S) = ksz);
    if sK then nSK := nSK + 1; fi;
    any_e_j := false; any_c1_j := false;
    for j in [1..k] do
      ntot := ntot + 1;
      if sK then Jp := K; else Jp := Stabilizer(S, orbs[j], OnSets); fi;
      e := (Size(Jp) = ksz);
      x0 := orbs[j][1];
      if sK then c1 := true; else c1 := IsSubgroup(K, Stabilizer(S, x0)); fi;
      sub := subn[j];
      if e then ne := ne + 1; any_e_j := true; fi;
      if c1 then nc1 := nc1 + 1; any_c1_j := true; fi;
      if sub then nsub := nsub + 1; fi;
      if e and not sub then nesub := nesub + 1; fi;
      if e and not c1 and not sub then neonly := neonly + 1; fi;
      if c1 and not e then nviol1 := nviol1 + 1; fi;
      if sub and not e then nviol2 := nviol2 + 1; fi;
    od;
    if any_e_j then nE := nE + 1; fi;
    if any_c1_j then nC1 := nC1 + 1; fi;
  od;
  return rec(i := r.i, m := r.m, A := r.A, Ksz := ksz, k := k, Ntsz := Size(Nt), D := d, c := r.c, nrep := Length(RR.reps),
             exh := RR.exhaustive, total := RR.total, nSK := nSK, nE := nE, nC1 := nC1, tot := ntot, e := ne, c1 := nc1, sub := nsub,
             esub := nesub, eonly := neonly, viol1 := nviol1, viol2 := nviol2, nsubj := Number(subn, x -> x));
end;

cnt := rec(n := 0, cd0 := 0, cd1 := 0, cd1E := 0, cd1C1 := 0, cd1Sub := 0, cd1Eonly := 0, cd1None := 0, cd1NoneNonExh := 0, viol1 := 0, viol2 := 0,
           cd0Eany := 0, allE := 0, allC1 := 0, zero := 0);
t0 := Runtime();
for ii in [FROM..TO] do
  rr := TYPEDATA[ii + 1];
  if ONLYCD1 and rr.c = rr.D then continue; fi;
  if rr.D < 2 then Print("# i=", rr.i, " D=", rr.D, " 건너뜀\n"); continue; fi;
  x := CheckOneMarker(rr);
  cnt.n := cnt.n + 1;
  cnt.viol1 := cnt.viol1 + x.viol1; cnt.viol2 := cnt.viol2 + x.viol2;
  if x.nE = x.nrep and x.nrep > 0 then cnt.allE := cnt.allE + 1; fi;
  if x.nC1 = x.nrep and x.nrep > 0 then cnt.allC1 := cnt.allC1 + 1; fi;
  if x.nrep = 0 then cnt.zero := cnt.zero + 1; fi;
  if x.c = x.D then
    cnt.cd0 := cnt.cd0 + 1;
    if x.nE > 0 then cnt.cd0Eany := cnt.cd0Eany + 1; fi;
  else
    cnt.cd1 := cnt.cd1 + 1;
    if x.nE > 0 then cnt.cd1E := cnt.cd1E + 1; fi;
    if x.nC1 > 0 then cnt.cd1C1 := cnt.cd1C1 + 1; fi;
    if x.nsubj > 0 and x.esub < x.e then cnt.cd1Sub := cnt.cd1Sub + 1; fi;
    if x.nE > 0 and x.nC1 = 0 and x.nsubj = 0 then cnt.cd1Eonly := cnt.cd1Eonly + 1; fi;
    if x.nE = 0 then
      cnt.cd1None := cnt.cd1None + 1;
      if not x.exh then cnt.cd1NoneNonExh := cnt.cd1NoneNonExh + 1; fi;
    fi;
  fi;
  Print("M ", x.i, " ", x.m, " ", x.A, " ", x.Ksz, " ", x.k, " ", x.Ntsz, " D", x.D, " c", x.c, " nrep=", x.nrep, "/", x.total, " exh=", x.exh,
        " SK=", x.nSK, " E=", x.nE, " C1=", x.nC1, " | 쌍 ", x.tot, " e=", x.e, " c1=", x.c1, " sub=", x.sub, " e¬sub=", x.esub,
        " e¬c1¬sub=", x.eonly, " 위반(c1¬e,sub¬e)=", x.viol1, ",", x.viol2, " nsubj=", x.nsubj, "\n");
od;
Print("# 요약: 유형 ", cnt.n, "개 (i = ", FROM, "..", TO, ", MAXREP=", MAXREP, ", SEED=", SEED, "); c = D 인 것 ", cnt.cd0, "개(그 가운데 e 있는 chi0 가 있는 것 ", cnt.cd0Eany, "),",
      " c = D + 1 인 것 ", cnt.cd1, "개: e 있는 chi0 가 있는 것 ", cnt.cd1E, ", c1 있는 것 ", cnt.cd1C1, ", e 가 있는데 c1 도 sub 도 없는 것 ", cnt.cd1Eonly,
      ", e 없는 것 ", cnt.cd1None, "(그 가운데 표본이라 못 믿는 것 ", cnt.cd1NoneNonExh, "); 모든 chi0 에서 e 가 있는 유형 ", cnt.allE, ", 모든 chi0 에서 c1 이 있는 유형 ", cnt.allC1,
      "; 정칙 색칠이 하나도 안 나온 유형 ", cnt.zero, "; 점검 위반 (c1 이고 e 아님) ", cnt.viol1, ", (sub 이고 e 아님) ", cnt.viol2, "; 시간 ", Int((Runtime() - t0) / 1000), "초\n");
