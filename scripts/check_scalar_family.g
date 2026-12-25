# scripts/check_scalar_family.g
# 스칼라 가족 시험. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 유형: q = 2^e, F_q^s 를 F_2^m (m = e s) 로 보고 A = GL(m,2), Γ = AGL(m,2)(2^m 점 위의 순열군), K = F_q^× (스칼라 곱; 영벡터만 고정).
#   K-궤도는 {0} 과 사영점 (q^s - 1)/(q - 1) 개(F_q-직선에서 0 을 뺀 것)이고, N_Γ(K) = ΓL(s,q), Ñ = PΓL(s,q) 가 사영점들 위에 자연스럽게 작용한다(영 궤도는 고정).
#   (q, s) = (4, 2) 가 노트의 m = 4, c = 5 인 S_5 유형이다.
# 이 스크립트가 하는 일(분할이나 SAT 없이 GAP 의 군 연산으로):
#   (1) Γ, K, N = ΓL(s,q) 를 만들고 |Γ|, |N|, N 이 K 를 정규화함을 확인한다(m <= CHECKNORMM 이면 GAP 의 Normalizer 와도 견준다).
#   (2) D = D(Ñ, 𝒪): d = 2, 3, ... 으로 정칙 색칠(Ñ 안정자가 자명한 색칠)을 찾는다. d^k' <= EXLIM 이면 사영점(k' 개)의 d-색칠을 모두 열거해
#       작은 d 의 없음을 확인한다(exact), 아니면 무작위로 찾는다(찾으면 상계 D <= d 는 확실, 하계는 앞선 d 의 열거가 있었을 때만 확실).
#   (3) c 의 상계: D-색칠 chi0 의 Γ-안정화군 S 가 K 이면 c = D. 아니면 K-궤도 하나(o*)만 새 색으로 바꾼 색칠의 안정화군 Stab_S(o*) 가 K 인지 본다(c <= D + 1).
#       모든 chi0 를 훑을 수 있으면(열거 가능) c 를 정확히 가린다: c = D 인 chi0 가 있는가.
# 사용 (저장소 맨 위 폴더에서):
#   gap -q -o 3g -c 'Q := 8; SS := 2; Read("scripts/check_scalar_family.g"); QUIT;' < /dev/null
#   선택: MAXREP := 60 (시험할 chi0 의 수), TRIES := 4000, EXLIM := 2200000, CHECKNORMM := 6, SEED := 20261226
#   Γ-안정화군의 위수를 GAP 의 Stabilizer 대신 C 도구로 세려면(m = 8 에서 필요): gcc -O2 -o affstab scripts/affstab.c 로 만든 뒤
#     gap -q -o 3g -c 'Q := 16; SS := 2; USEC := true; CBIN := "./affstab"; CTMP := "./tmp_sf"; Read("scripts/check_scalar_family.g"); QUIT;' < /dev/null
# 출력: 한 줄 요약 F q s m |Γ| |N| k D(exact 여부) c 판정 ... 과 세부.

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(MAXREP) then MAXREP := 60; fi;
if not IsBound(TRIES) then TRIES := 4000; fi;
if not IsBound(EXLIM) then EXLIM := 2200000; fi;
if not IsBound(CHECKNORMM) then CHECKNORMM := 6; fi;
if not IsBound(SEED) then SEED := 20261226; fi;
if not IsBound(USEC) then USEC := false; fi;
# USEC := true 이면 CBIN(scripts/affstab.c 를 gcc -O2 로 만든 실행 파일의 경로)과 CTMP(임시 파일 경로 접두어)를 먼저 정해야 한다.
if USEC and not IsBound(CBIN) then Error("USEC 이면 CBIN 을 먼저 정한다"); fi;
if USEC and not IsBound(CTMP) then Error("USEC 이면 CTMP 를 먼저 정한다"); fi;
Reset(GlobalMersenneTwister, SEED);

When := function(c, a, b) if c then return a; else return b; fi; end;

# 비트 목록 -> 점 번호
BitsToIdx := function(b) return 1 + Sum([1..Length(b)], i -> b[i] * 2^(i-1)); end;
IdxToBits := function(idx, m)
  local t, b;
  t := idx - 1;
  b := CoefficientsQadic(t, 2);
  return Concatenation(b, ListWithIdenticalEntries(m - Length(b), 0));
end;

# F_q^s 의 한 점 번호 <-> (a_1..a_s)
MakeFamily := function(q, s)
  local e, F, z, B, m, n, Enc, Dec, vecs, PermOfMap, PermOfBits, trans, swap12, cyc, tv, G, K, Kgen, frob, gl, N, ok, glsz, i, f, one, zero, dsc;
  e := LogInt(q, 2);
  if 2^e <> q then Error("q 는 2 의 거듭제곱이어야 한다"); fi;
  F := GF(q); z := PrimitiveElement(F); B := Basis(F); one := One(F); zero := Zero(F);
  m := e * s; n := 2^m;
  Enc := function(a)
    local bits;
    bits := Concatenation(List(a, x -> List(Coefficients(B, x), IntFFE)));
    return BitsToIdx(bits);
  end;
  Dec := function(idx)
    local bits;
    bits := IdxToBits(idx, m);
    return List([1..s], j -> Sum([1..e], i -> bits[(j-1)*e + i] * B[i], zero));
  end;
  vecs := List([1..n], Dec);
  if List(vecs, Enc) <> [1..n] then Error("Enc/Dec 불일치"); fi;
  PermOfMap := function(f) return PermList(List([1..n], idx -> Enc(f(vecs[idx])))); end;
  PermOfBits := function(f) return PermList(List([1..n], idx -> BitsToIdx(f(IdxToBits(idx, m))))); end;
  # AGL(m,2): 평행이동 e_1, 좌표 호환 (1 2), 좌표 순환, 가로변환 x -> x + x_1 e_2
  trans := PermOfBits(function(b) local c; c := ShallowCopy(b); c[1] := (c[1] + 1) mod 2; return c; end);
  swap12 := PermOfBits(function(b) local c; c := ShallowCopy(b); c[1] := b[2]; c[2] := b[1]; return c; end);
  cyc := PermOfBits(function(b) return Concatenation(b{[2..Length(b)]}, [b[1]]); end);
  tv := PermOfBits(function(b) local c; c := ShallowCopy(b); c[2] := (b[2] + b[1]) mod 2; return c; end);
  G := Group(trans, swap12, cyc, tv);
  # GL(m,2) 의 위수
  glsz := Product([0..m-1], i -> 2^m - 2^i);
  if Size(G) <> n * glsz then Error("|AGL(m,2)| 불일치: ", Size(G), " ", n * glsz); fi;
  Kgen := PermOfMap(a -> List(a, x -> z * x));
  K := Group(Kgen);
  if Size(K) <> q - 1 then Error("|K| 불일치"); fi;
  # N = ΓL(s,q): GL(s,q) 의 생성원과 프로베니우스
  gl := [ PermOfMap(function(a) local c; c := ShallowCopy(a); c[1] := z * a[1]; return c; end) ];
  if s >= 2 then
    Add(gl, PermOfMap(function(a) local c; c := ShallowCopy(a); c[1] := a[2]; c[2] := a[1]; return c; end));
    Add(gl, PermOfMap(function(a) local c; c := ShallowCopy(a); c[1] := a[1] + a[2]; return c; end));
  fi;
  if s >= 3 then
    Add(gl, PermOfMap(function(a) return Concatenation(a{[2..Length(a)]}, [a[1]]); end));
  fi;
  frob := PermOfMap(a -> List(a, x -> x^2));
  N := Group(Concatenation(gl, [frob]));
  ok := ForAll(GeneratorsOfGroup(N), g -> ForAll(GeneratorsOfGroup(K), k -> k^g in K)) and IsSubgroup(G, N);
  if not ok then Error("N 이 K 를 정규화하지 않거나 Γ 안에 없다"); fi;
  if not (Kgen in N) then Error("K 가 N 안에 없다"); fi;
  glsz := Product([0..s-1], i -> q^s - q^i);
  if Size(N) <> glsz * e then Error("|ΓL(s,q)| 불일치: ", Size(N), " ", glsz * e); fi;
  return rec(q := q, s := s, e := e, m := m, n := n, G := G, K := K, N := N);
end;

# Nt 안정자가 자명한 색칠인가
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

# 투영점 위의 d-색칠 가운데 정칙인 것의 대표들(열거 가능하면 모두). 반환 rec(reps, exhaustive, total)
# Nt 는 k 점(영 궤도 포함) 위의 군. 영 궤도(크기 1, 고정)의 색은 1 로 둔다. projidx = 사영점 번호 목록.
RegularRepsFam := function(Nt, k, projidx, d)
  local kk, sz, res, os, o, all, t, chi, pc, full, sets, CollectFrom;
  kk := Length(projidx);
  sz := Size(Nt);
  res := [];
  full := function(pcol)
    local c, i;
    c := ListWithIdenticalEntries(k, 1);
    for i in [1..kk] do c[projidx[i]] := pcol[i]; od;
    return c;
  end;
  if d^kk <= EXLIM then
    if d = 2 then
      os := Orbits(Nt, Combinations(projidx), OnSets);
      for o in os do
        if Length(o) = sz then Add(res, full(List([1..kk], i -> When(projidx[i] in o[1], 2, 1)))); fi;
      od;
    else
      # Nt 를 사영점 위의 작용으로 줄여 색칠 목록(Tuples)의 궤도를 센다
      os := Orbits(Action(Nt, projidx), Tuples([1..d], kk), Permuted);
      for o in os do
        if Length(o) = sz then Add(res, full(o[1])); fi;
      od;
    fi;
    all := Length(res);
    if all > MAXREP then res := List(Set(List([1..MAXREP], i -> Random([1..all]))), i -> res[i]); fi;
    return rec(reps := res, exhaustive := (all <= MAXREP), total := all, proven := true);
  fi;
  for t in [1..TRIES] do
    chi := List([1..k], i -> 1);
    for o in projidx do chi[o] := Random([1..d]); od;
    if StabTrivialCol(Nt, chi) then
      Add(res, chi);
      if Length(res) >= MAXREP then break; fi;
    fi;
  od;
  return rec(reps := res, exhaustive := false, total := Length(res), proven := false);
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

# C 도구(scripts/affstab.c)로 점 색칠 목록(각각 길이 2^m)의 아핀 안정화군 위수를 센다. cap 을 넘으면 -1.
CountAffStab := function(m, colorings, cap)
  local inf, outf, c, out, line, res, str;
  inf := Concatenation(CTMP, "_in.txt"); outf := Concatenation(CTMP, "_out.txt");
  PrintTo(inf, m, " ", Length(colorings), " ", cap, "\n");
  for c in colorings do AppendTo(inf, JoinStringsWithSeparator(List(c, String), " "), "\n"); od;
  Exec(Concatenation(CBIN, " < ", inf, " > ", outf));
  str := StringFile(outf);
  res := List(SplitString(str, "\n"), x -> Int(x));
  res := Filtered(res, x -> x <> fail);
  if Length(res) <> Length(colorings) then Error("C 도구 출력의 줄 수가 다르다"); fi;
  return res;
end;

# K-궤도 색 chi 를 점 색으로 (점 x+1 의 색)
PointColors := function(orbs, chi, n)
  local col, j, x;
  col := ListWithIdenticalEntries(n, 0);
  for j in [1..Length(orbs)] do for x in orbs[j] do col[x] := chi[j]; od; od;
  return col;
end;

AnalyzeFamily := function(q, s)
  local fam, G, K, N, orbs, k, Nt, ker, projidx, d, RR, exactD, D, chi, S, ksz, j, Jp, x0, nSK, nE, nrep, anyE, e, c1, nC1, nc1pairs, npairs, nepairs,
        t0, Dfound, dstr, cstr, lowerOK, Nt0, tD, tC, zeroidx, nrm, kproj, cnt0, cols1, cnts;
  t0 := Runtime();
  fam := MakeFamily(q, s);
  G := fam.G; K := fam.K; N := fam.N; ksz := Size(K);
  Print("F q=", q, " s=", s, " m=", fam.m, " |Γ|=", Size(G), " |K|=", ksz, " |N|=", Size(N), " (", Int((Runtime() - t0) / 1000), "초 구성)\n");
  if fam.m <= CHECKNORMM then
    nrm := Normalizer(G, K);
    Print("  Normalizer 견줌: |N_Γ(K)| = ", Size(nrm), "  ", When(Size(nrm) = Size(N) and nrm = N, "ΓL(s,q) 와 같다", "다르다!"), "\n");
  fi;
  orbs := Set(List(Orbits(K, [1..fam.n]), Set));
  k := Length(orbs);
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  ker := Size(N) / Size(Nt);
  zeroidx := First([1..k], j -> Length(orbs[j]) = 1);
  projidx := Filtered([1..k], j -> j <> zeroidx);
  Print("  K-궤도 ", k, "개(크기 ", Collected(List(orbs, Length)), "), |Ñ| = ", Size(Nt), " (핵 위수 ", ker, "; K 가 닫혔으면 ", ksz, "), Ñ-궤도 ", Collected(List(Orbits(Nt, [1..k]), Length)), "\n");
  # D 구하기
  tD := Runtime();
  lowerOK := true;   # 지금까지 작은 d 의 없음이 열거로 확인됐는가
  D := fail; RR := fail;
  for d in [2..k] do
    RR := RegularRepsFam(Nt, k, projidx, d);
    if Length(RR.reps) > 0 then D := d; exactD := lowerOK; break; fi;
    if not RR.proven then lowerOK := false; fi;
  od;
  Print("  D = ", D, " (", When(exactD, "하계 열거로 확인", "하계는 열거하지 못함(무작위로 못 찾았을 뿐)"), "), 정칙 색칠 대표 ", Length(RR.reps), "개 (전체 ", RR.total, When(RR.proven, "", "+"), "), ",
        Int((Runtime() - tD) / 1000), "초\n");
  # c 상계
  tC := Runtime();
  nSK := 0; nE := 0; nC1 := 0; npairs := 0; nepairs := 0; nc1pairs := 0;
  if USEC then
    # 점 위 색칠로 바꿔 C 도구가 아핀 안정화군의 위수를 정의 그대로 센다 (cap = |K|: 넘으면 안정화군 > K).
    for chi in RR.reps do
      cnt0 := CountAffStab(fam.m, [PointColors(orbs, chi, fam.n)], ksz)[1];
      if cnt0 = ksz then nSK := nSK + 1; nE := nE + 1; continue; fi;
      cols1 := List([1..k], j -> PointColors(orbs, List([1..k], i -> When(i = j, D + 1, chi[i])), fam.n));
      cnts := CountAffStab(fam.m, cols1, ksz);
      npairs := npairs + k;
      nepairs := nepairs + Number(cnts, x -> x = ksz);
      if ForAny(cnts, x -> x = ksz) then nE := nE + 1; fi;
    od;
  else
  for chi in RR.reps do
    S := StabOfColoring(G, orbs, chi, ksz);
    if Size(S) = ksz then nSK := nSK + 1; nE := nE + 1; nC1 := nC1 + 1; continue; fi;
    anyE := false; c1 := false;
    for j in [1..k] do
      npairs := npairs + 1;
      Jp := Stabilizer(S, orbs[j], OnSets);
      if Size(Jp) = ksz then nepairs := nepairs + 1; anyE := true; fi;
      x0 := orbs[j][1];
      if IsSubgroup(K, Stabilizer(S, x0)) then nc1pairs := nc1pairs + 1; c1 := true; fi;
    od;
    if anyE then nE := nE + 1; fi;
    if c1 then nC1 := nC1 + 1; fi;
  od;
  fi;
  nrep := Length(RR.reps);
  if nSK > 0 then
    cstr := Concatenation("c = D = ", String(D), When(exactD, "", " 이하"), " (S = K 인 D-색칠이 있다: ", String(nSK), "/", String(nrep), ")");
  elif nE > 0 then
    cstr := Concatenation("c <= D + 1 = ", String(D + 1), " (D-색칠 ", String(nrep), "개 가운데 S = K 인 것 0, 새 색 한 궤도로 되는 것 ", String(nE), "; ",
                          When(RR.exhaustive, "D-색칠을 모두 훑었으므로 c = D + 1", "표본이라 c = D 가 아니라고는 못 한다"), ")");
  else
    cstr := Concatenation("D-색칠 ", String(nrep), "개로는 c <= D + 1 이 안 보였다");
  fi;
  Print("  c: ", cstr, "\n");
  Print("  쌍 통계(S ≠ K 인 chi0 에서; ", When(USEC, "C 도구로 센 값", "GAP 의 안정자"), "): 쌍 ", npairs, ", e(J'=K) ", nepairs, When(USEC, "", Concatenation(", c1(S_x0<=K) ", String(nc1pairs))), "; chi0 가운데 e 가 있는 것 ", nE, When(USEC, "", Concatenation(", c1 이 있는 것 ", String(nC1))), ", S = K 인 것 ", nSK, " (", Int((Runtime() - tC) / 1000), "초)\n");
  Print("RESULT q=", q, " s=", s, " m=", fam.m, " k=", k, " |Ñ|=", Size(Nt), " D=", D, When(exactD, "", "?"), " nrep=", nrep, " SK=", nSK, " E=", nE, " C1=", nC1, " 시간 ", Int((Runtime() - t0) / 1000), "초\n");
  return rec(D := D, exactD := exactD, SK := nSK, E := nE, nrep := nrep);
end;

if IsBound(Q) and IsBound(SS) then AnalyzeFamily(Q, SS); fi;
