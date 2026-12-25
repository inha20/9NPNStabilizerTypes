# aplus_fast.g
# ============
# A = A0 (+) I_r (A0 <= GL(m0,2) 닫힌 군, 뒤 r 개 좌표를 고정)일 때 K 목록과 안 나타나는 유형을 곱 구조로 빨리 만든다.
#   뒤 r 개 좌표의 평행이동은 Gamma 의 모든 원소와 가환이라 Gamma = Gamma0 x F_2^r (Gamma0 = V0 x| A0) 이다.
#   K <= Gamma, K ∩ V = 1 이면 K 는 K1 (Gamma0 로의 사영; K1 ∩ V0 = 1)에서 F_2^r 로 가는 준동형 phi 의 그래프 {(k, phi(k))} 이다.
#   그래서 K 의 Gamma-켤레류는 (K1 의 Gamma0-켤레류, phi 의 N_{Gamma0}(K1)-궤도)와 일대일이다.
#   phi 는 K1 의 최대 초등가환 2-몫 Q = K1/(K1' K1^2) = F_2^s 를 거치므로 phi = (Q 의 좌표) * L (L 은 s x r 행렬)이고, N_{Gamma0}(K1) 는 L 에 왼쪽 곱으로 작용한다.
# 일반 방법(scripts/analyze_two_group_absent.g 의 KListOfA)은 Gamma 의 위수가 크면 K 류 목록 단계가 몇 시간씩 걸린다. 이 방법은 m0 에서의 목록만 쓴다.
# 점검은 scripts/run_m5_aplus.g 에서 한다: 일반 방법으로 끝난 표본과 K 류의 수, 닫힌 K 의 수, 안 나타나는 K 의 수를 견준다(노트 3절 "일반 n (7)").
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

# a: 2^m0 점 위의 순열을 2^M 점 위에서 낮은 m0 비트에만 작용하는 순열로 올린다(점 = 정수 + 1).
LiftToM := function(a, m0, M)
  local n20;
  n20 := 2^m0;
  return PermList(List([1..2^M], function(p) local x, low, hi; x := p - 1; low := x mod n20; hi := x - low;
                                   return ((low + 1)^a - 1) + hi + 1; end));
end;

# 새 좌표 e_{m0+j} 에 의한 평행이동(비트 m0+j-1 을 뒤집는다).
TransNew := function(m0, M, j)
  local b;
  b := 2^(m0 + j - 1);
  return PermList(List([1..2^M], function(p) local x; x := p - 1;
                                   if QuoInt(x, b) mod 2 = 0 then return x + b + 1; else return x - b + 1; fi; end));
end;

# K1 (Gamma0 의 부분군)의 최대 초등가환 2-몫과 좌표.
HomData := function(K1)
  local N2, h, Q, basis, s, els, coordsOfEl, v, el, i, pre, gensK;
  if Size(K1) = 1 then return rec(s := 0, h := fail, basis := [], pre := [], coord := x -> []); fi;
  N2 := Subgroup(K1, Concatenation(GeneratorsOfGroup(DerivedSubgroup(K1)), List(Elements(K1), x -> x^2), [()]));
  h := NaturalHomomorphismByNormalSubgroup(K1, N2);
  Q := Image(h);
  s := LogInt(Size(Q), 2);
  if Size(Q) <> 2^s then Error("몫이 초등가환 2-군이 아님"); fi;
  if s = 0 then return rec(s := 0, h := h, basis := [], pre := [], coord := x -> []); fi;
  basis := IndependentGeneratorsOfAbelianGroup(Q);
  if Length(basis) <> s then Error("기저 길이"); fi;
  els := []; coordsOfEl := [];
  for v in Tuples([0, 1], s) do
    el := Identity(Q);
    for i in [1..s] do if v[i] = 1 then el := el * basis[i]; fi; od;
    Add(els, el); Add(coordsOfEl, v * One(GF(2)));
  od;
  if Length(Set(els)) <> 2^s then Error("기저가 독립이 아님"); fi;
  pre := List(basis, b -> PreImagesRepresentative(h, b));
  return rec(s := s, h := h, basis := basis, pre := pre,
             coord := function(x) return coordsOfEl[Position(els, Image(h, x))]; end);
end;

# 곱 구조로 K 목록을 만든다. Gamma0, V0, A0 는 m0 에서의 군(점 1..2^m0 위), 반환: rec(Gamma, V, A, Ks).
KListOfAplus := function(m0, r, Gamma0, V0, A0)
  local M, n2, liftgens, newtr, Gamma, V, A, K1s, Ks, K1, hd, N1, s, Ms, n, ni, Lall, Lorbs, G, act, orb, L, gensK, g, c, vec, tv, key,
        lifted, i, j, bits;
  M := m0 + r; n2 := 2^M;
  newtr := List([1..r], j -> TransNew(m0, M, j));
  Gamma := Group(Concatenation(List(GeneratorsOfGroup(Gamma0), a -> LiftToM(a, m0, M)), newtr), ());
  V := Group(Concatenation(List(GeneratorsOfGroup(V0), a -> LiftToM(a, m0, M)), newtr), ());
  A := Stabilizer(Gamma, 1);
  if Size(Gamma) <> 2^r * Size(Gamma0) then Error("Gamma 의 위수"); fi;
  if Size(A) <> Size(A0) then Error("A 의 위수"); fi;
  K1s := KListOfA(2^m0, Gamma0, V0, A0);
  Ks := [];
  for K1 in K1s do
    hd := HomData(K1);
    s := hd.s;
    N1 := Normalizer(Gamma0, K1);
    # L 은 s x r 행렬(s = 0 이면 빈 행렬 하나)
    if s = 0 then
      Lall := [ [] ];
      Lorbs := [ [] ];
    else
      Lall := List(Tuples([0, 1], s * r), t -> List([1..s], i -> t{[(i-1)*r+1..i*r]} * One(GF(2))));
      Ms := [];
      for n in GeneratorsOfGroup(N1) do
        ni := List([1..s], i -> hd.coord(n * hd.pre[i] * n^-1));
        Add(Ms, ni);
      od;
      if Length(Ms) = 0 then Lorbs := List(Lall, L -> L);
      else
        G := Group(Ms);
        act := function(L, Mx) return Mx * L; end;
        Lall := List(Lall, L -> ImmutableMatrix(GF(2), L));
        Lorbs := List(Orbits(G, Lall, act), o -> o[1]);
      fi;
    fi;
    for L in Lorbs do
      gensK := [];
      for g in GeneratorsOfGroup(K1) do
        lifted := LiftToM(g, m0, M);
        if s > 0 then
          vec := hd.coord(g) * L;                      # F_2^r 의 벡터(GF(2) 원소 r 개)
          for j in [1..r] do if vec[j] = One(GF(2)) then lifted := lifted * newtr[j]; fi; od;
        fi;
        Add(gensK, lifted);
      od;
      Add(Ks, Group(gensK, ()));
    od;
  od;
  return rec(Gamma := Gamma, V := V, A := A, Ks := Ks);
end;

# 곱 구조로 K 목록을 만들고, 닫힌 K 마다 안 나타나는지(CoverAbsent) 가린다. A = A0 (+) I_r, m = m0 + r.
# 반환: A 가 닫히지 않았으면 rec(closed := false, ...), 아니면 rec(closed := true, A, Gamma, sizesA, nK, nClosed, types := [rec(kk, K, Ksz, k, korb, Nsz), ...]).
AbsentTypesOfAplus := function(m0, r, Gamma0, V0, A0)
  local m, n2, G, P, d, Gamma, A, Ks, orbsA, S, O, sizesA, kk, K, orbsK, isAbs, res;
  m := m0 + r; n2 := 2^m;
  G := GroupsOfM(m); P := G.P;
  d := KListOfAplus(m0, r, Gamma0, V0, A0);
  Gamma := d.Gamma; A := d.A; Ks := d.Ks;
  if not IsSubgroup(P, A) then Error("A 가 GL(m,2) 의 부분군이 아님"); fi;
  if G.V <> d.V then Error("V 가 표준 평행이동군과 다름"); fi;
  orbsA := List(Orbits(A, [2..n2]), Set);
  S := P;
  for O in orbsA do S := Stabilizer(S, O, OnSets); od;
  sizesA := SortedList(List(orbsA, Length));
  if Size(S) <> Size(A) then return rec(closed := false, A := A, sizesA := sizesA, stab := Size(S)); fi;
  res := rec(closed := true, A := A, Gamma := Gamma, sizesA := sizesA, nK := Length(Ks), nClosed := 0, types := []);
  for kk in [1..Length(Ks)] do
    K := Ks[kk];
    orbsK := OrbSets(K, n2);
    if not ClosedInGroup(Gamma, K, orbsK) then continue; fi;
    res.nClosed := res.nClosed + 1;
    isAbs := CoverAbsent(Gamma, K, orbsK, n2);
    if isAbs = fail then Error("CoverAbsent 가 미정: kk=", kk); fi;
    if isAbs then
      Add(res.types, rec(kk := kk, K := K, Ksz := Size(K), k := Length(orbsK), korb := SortedList(List(orbsK, Length)),
                         Nsz := Size(Normalizer(Gamma, K))));
    fi;
  od;
  return res;
end;

# DumpAbsentTypesOfA(m, A, ci)(scripts/dump_absent_types.g)와 같은 줄을 낸다(덤프 형식이 같다). 반환: 안 나타나는 유형의 수, A 가 닫히지 않았으면 fail.
DumpAbsentTypesOfAplus := function(m0, r, Gamma0, V0, A0, ci)
  local m, n2, res, ty;
  m := m0 + r; n2 := 2^m;
  Reset(GlobalMersenneTwister, 1);
  res := AbsentTypesOfAplus(m0, r, Gamma0, V0, A0);
  if not res.closed then Print("# A 가 닫히지 않음 |A|=", Size(res.A), " 안정화군 ", res.stab, "\n"); return fail; fi;
  Print("# A ci=", ci, " |A|=", Size(res.A), " 궤도 크기 ", res.sizesA, "\n");
  Print("# K 류 ", res.nK, "개\n");
  for ty in res.types do
    Print("T ", m, " ", ci, " ", Size(res.A), " ", ty.kk, " ", ty.Ksz, " ", ty.k, " ", ty.korb, " ", ty.Nsz, " ", res.sizesA, " ",
          List(GeneratorsOfGroup(res.Gamma), g -> ListPerm(g, n2)), " ",
          List(GeneratorsOfGroup(ty.K), g -> ListPerm(g, n2)), "\n");
  od;
  Print("# 닫힌 K ", res.nClosed, "개, 안 나타나는 K ", Length(res.types), "개\n");
  Print("TOTAL ", m, " ", Length(res.types), "\n");
  return Length(res.types);
end;
