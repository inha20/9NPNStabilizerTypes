# scripts/check_m6_sample.g
# 노트 3절 "일반 n (7)" (파): m = 6 의 표본 A 에서 안 나타나는 K 를 모두 찾고 c <= D + 1 이 깨지는 유형이 있는지 훑는다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. m = 6 에서는 c 를 정확히 구하지 않는다. 안 나타나는 닫힌 K(scripts/type_driven_absent.g 의 CoverAbsent)마다 D 를 구하고(정칙 D-색칠은 D^k <= LIMIT 이면 전수,
#   아니면 무작위), 정칙 D-색칠 chi0 가운데 S = Stab_Γ(chi0) = K 인 것이 있으면 c = D 이고, 아니면 S 안에서 Stab_S(o*) = K 인 K-궤도 o* 가 있는 chi0 를 찾아
#   c <= D + 1 이 서는지 본다(단일 표식). 둘 다 못 찾으면 상태 NONE 이고 그 유형이 반례일 수 있으므로 c 를 정확히 구해야 한다.
#   상태 D1 은 안 나타나는데 Ñ = 1 인 경우로 c <= D + 1 이 틀렸다는 뜻이다(나와서는 안 된다).
#   SKIPACLOSED := true 를 주면 A 가 닫힌 군인지(A 가 자기 궤도를 모두 고정하는 GL(6,2) 의 원소 전체인지) 확인하지 않는다. 그 확인이 GL(6,2) 안의 안정자 계산이라 큰 A 에서 오래 걸리기 때문이다.
#   c <= D + 1 은 Γ = V ⋊ A 가 AGL(m,2) 의 부분군이면 A 가 닫혔는지와 상관없이 말이 되는 명제이므로 닫힘을 건너뛴 표본도 그 명제의 점검이다. 다만 그 표본이 B_n 의 유형이라는 보장은 없다.
# 출력 줄: R 표본이름 K번호 |K| k |Ñ| D 전수여부 상태(c=D, c<=D+1, NONE, D1). 마지막에 요약.
#
# 사용 (저장소 맨 위 폴더에서):
#   gap -q -o 5g -c 'SKIPACLOSED := true; Read("scripts/check_m6_sample.g"); A := SampleA6("S7"); RunSample6(6, A, "S7"); QUIT;' < /dev/null
#   표본 이름: S7, S6x1, L3L3, L3wr2, L2xL2xL2, L4xL2.  선택: LIMIT := 70000;  MAXREP := 60;  TRIES := 6000;  SEED := 20261226;  KMAXORB := 40 (K-궤도가 이보다 많은 유형은 생략)
# 한계: 표본은 m = 6 의 닫힌 A 전체가 아니라 몇 개이고, K 의 류와 닫힘, 안 나타남은 scripts/type_driven_absent.g 와 scripts/analyze_two_group_absent.g 의 함수에 기댄다.

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
Read("scripts/type_driven_absent.g");
Read("scripts/analyze_two_group_absent.g");
if not IsBound(LIMIT) then LIMIT := 70000; fi;
if not IsBound(MAXREP) then MAXREP := 60; fi;
if not IsBound(TRIES) then TRIES := 6000; fi;
if not IsBound(SEED) then SEED := 20261226; fi;
if not IsBound(KMAXORB) then KMAXORB := 40; fi;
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
RegularRepsD := function(Nt, k, d)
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
    return rec(reps := res, exhaustive := true, total := all);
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

# 한 유형 (Gamma, K) 분석. 반환 rec
AnalyzeK := function(Gamma, K, orbs, n2)
  local ksz, N, Nt, k, d, RR, chi, S, j, Jp, nSK, nGood, foundSK, foundGood, exhD, dmax, tot, x0, c1, anyc1;
  ksz := Size(K);
  k := Length(orbs);
  N := Normalizer(Gamma, K);
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  d := 1;
  if Size(Nt) = 1 then
    return rec(k := k, Nt := 1, D := 1, exhD := true, status := "D1");
  fi;
  exhD := true;
  for d in [2..k] do
    RR := RegularRepsD(Nt, k, d);
    if Length(RR.reps) > 0 then break; fi;
    if not RR.exhaustive then exhD := false; fi;
  od;
  foundSK := false; foundGood := false; tot := 0;
  for chi in RR.reps do
    S := StabOfColoring(Gamma, orbs, chi, ksz);
    tot := tot + 1;
    if Size(S) = ksz then foundSK := true; break; fi;
    for j in [1..k] do
      Jp := Stabilizer(S, orbs[j], OnSets);
      if Size(Jp) = ksz then foundGood := true; break; fi;
    od;
  od;
  return rec(k := k, Nt := Size(Nt), D := d, exhD := exhD, nreps := Length(RR.reps), exhReps := RR.exhaustive,
             status := When(foundSK, "c=D", When(foundGood, "c<=D+1", "NONE")));
end;

RunSample6 := function(m, A, tag)
  local n2, G, P, V, orbsA, S, O, Gamma, Ks, kk, K, orbsK, isAbs, nAbs, nClosed, sizesA, x, cnts, t0, nBig;
  n2 := 2^m;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  orbsA := List(Orbits(A, [2..n2]), Set);
  sizesA := SortedList(List(orbsA, Length));
  if not IsBound(SKIPACLOSED) then
    S := P;
    for O in orbsA do S := Stabilizer(S, O, OnSets); od;
    if Size(S) <> Size(A) then Print("# ", tag, ": A 가 닫히지 않음\n"); return fail; fi;
  fi;
  Gamma := ClosureGroup(V, A);
  Print("# ", tag, " |A|=", Size(A), " 궤도 크기 ", sizesA, "\n");
  t0 := Runtime();
  Ks := KListOfA(n2, Gamma, V, A);
  Print("# K 류 ", Length(Ks), "개 (", Int((Runtime() - t0) / 1000), "초)\n");
  nAbs := 0; nClosed := 0; nBig := 0;
  cnts := rec(D1 := 0, cD := 0, cD1 := 0, NONE := 0);
  for kk in [1..Length(Ks)] do
    K := Ks[kk];
    orbsK := OrbSets(K, n2);
    if not ClosedInGroup(Gamma, K, orbsK) then continue; fi;
    nClosed := nClosed + 1;
    isAbs := CoverAbsent(Gamma, K, orbsK, n2);
    if isAbs = fail then Print("U ", tag, " ", kk, " 미정\n"); continue; fi;
    if not isAbs then continue; fi;
    nAbs := nAbs + 1;
    if Length(orbsK) > KMAXORB then nBig := nBig + 1; Print("B ", tag, " ", kk, " |K|=", Size(K), " k=", Length(orbsK), " 생략(궤도 너무 많음)\n"); continue; fi;
    x := AnalyzeK(Gamma, K, orbsK, n2);
    if x.status = "D1" then cnts.D1 := cnts.D1 + 1; fi;
    if x.status = "c=D" then cnts.cD := cnts.cD + 1; fi;
    if x.status = "c<=D+1" then cnts.cD1 := cnts.cD1 + 1; fi;
    if x.status = "NONE" then cnts.NONE := cnts.NONE + 1; fi;
    Print("R ", tag, " ", kk, " |K|=", Size(K), " k=", x.k, " |N~|=", x.Nt, " D=", x.D, " exhD=", x.exhD, " ", x.status, "\n");
  od;
  Print("# ", tag, ": 닫힌 K ", nClosed, "개, 안 나타나는 K ", nAbs, "개 (궤도 너무 많아 생략 ", nBig, "개); D=1 안 나타남 ", cnts.D1, ", c=D ", cnts.cD,
        ", c<=D+1 (표식) ", cnts.cD1, ", 표식 못 찾음 ", cnts.NONE, "; 시간 ", Int((Runtime() - t0) / 1000), "초\n");
  return cnts;
end;

# 표본 A (m = 6)
SampleA6 := function(name)
  local G, mats, g, M, i, v, n, gens, F;
  G := GroupsOfM(6);
  mats := [];
  if name = "S7" then
    # F_2^7 의 짝수 무게 부분공간 위의 S_7 (기저 b_i = e_i + e_7)
    n := 7;
    gens := [(1,2), (1,2,3,4,5,6,7)];
    for g in gens do
      M := [];
      for i in [1..6] do
        v := ListWithIdenticalEntries(7, Zero(GF(2)));
        v[i^g] := v[i^g] + One(GF(2));
        v[7^g] := v[7^g] + One(GF(2));
        Add(M, v{[1..6]});
      od;
      Add(mats, M);
    od;
  elif name = "S6x1" then
    # 5차원 짝수 무게 부분공간 위의 S_6 + 1 차원 자명
    for g in [(1,2), (1,2,3,4,5,6)] do
      M := IdentityMat(6, GF(2));
      for i in [1..5] do
        v := ListWithIdenticalEntries(6, Zero(GF(2)));
        v[i^g] := v[i^g] + One(GF(2));
        v[6^g] := v[6^g] + One(GF(2));
        M[i]{[1..5]} := v{[1..5]};
        M[i][6] := Zero(GF(2));
      od;
      Add(mats, M);
    od;
  elif name = "L3L3" then
    for g in GeneratorsOfGroup(GL(3, 2)) do
      M := IdentityMat(6, GF(2)); M{[1..3]}{[1..3]} := g; Add(mats, M);
      M := IdentityMat(6, GF(2)); M{[4..6]}{[4..6]} := g; Add(mats, M);
    od;
  elif name = "L3wr2" then
    for g in GeneratorsOfGroup(GL(3, 2)) do
      M := IdentityMat(6, GF(2)); M{[1..3]}{[1..3]} := g; M{[4..6]}{[4..6]} := g; Add(mats, M);
    od;
    M := NullMat(6, 6, GF(2));
    for i in [1..3] do M[i][i+3] := One(GF(2)); M[i+3][i] := One(GF(2)); od;
    Add(mats, M);
  elif name = "L2xL2xL2" then
    for i in [0..2] do
      for g in GeneratorsOfGroup(GL(2, 2)) do
        M := IdentityMat(6, GF(2)); M{[2*i+1..2*i+2]}{[2*i+1..2*i+2]} := g; Add(mats, M);
      od;
    od;
  elif name = "L4xL2" then
    for g in GeneratorsOfGroup(GL(4, 2)) do
      M := IdentityMat(6, GF(2)); M{[1..4]}{[1..4]} := g; Add(mats, M);
    od;
    for g in GeneratorsOfGroup(GL(2, 2)) do
      M := IdentityMat(6, GF(2)); M{[5..6]}{[5..6]} := g; Add(mats, M);
    od;
  elif name = "S3wr2xS3" then
    Error("미구현");
  else
    Error("모르는 이름 ", name);
  fi;
  return Group(List(mats, M -> Image(G.hom, M)));
end;
