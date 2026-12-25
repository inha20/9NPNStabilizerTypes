# type_driven_absent.g
# ====================
# 닫혔지만 안 나타나는 군의 "유형" (A, K) 을 A 쪽에서 나열한다. 변수 개수 n 과 상관없는 유한 계산이다 (m = 2, 3, 4).
# 노트 `2026-11-12_stabilizer_types.md` 3절 "일반 n (5)" 가 쓴다.
#
# 배경(노트 3절 "일반 n (2)" 의 줄이기와 정리 E). 닫힌 군 H <= B_n 은 평행이동 부분 T = H ∩ Z_2^n 과
# 열의 중복도 mu : F_2^m \ {0} -> N (m = n - dim T) 와 K <= Gamma_mu = F_2^m x| A_mu (K ∩ F_2^m = 1) 로 정해지고
#   H 가 닫혔다  <=>  Stab_Gamma(g_K) = K   (g_K = K-궤도마다 다른 값),
#   H 가 나타난다 <=>  K-불변인 g : F_2^m -> {0,1} 가 있어 Stab_Gamma(g) = K.
# 닫힘과 나타남은 (A_mu, K) 에만 의존한다. A_mu 는 mu 의 수준집합 분할의 GL(m,2) 안 안정화군이다.
# 이 스크립트는 GL(m,2) 의 부분군 켤레류 A 가운데 "닫힌" 것(A = 자기 궤도 이름표의 안정화군, 곧 어떤 mu 의 A_mu)마다
#   Gamma_A = V x| A (V = 평행이동군) 안에서 K ∩ V = 1 인 부분군 K 의 Gamma_A-켤레류를 모두 나열하고,
#   K 가 닫혔는지, 닫혔다면 나타나는지를 가려서 낸다. 나타남 판정은 두 가지로 구현했다.
#     AppearsPair : 정의 그대로. K-불변 2-색칠마다 Gamma 에서의 안정화군 위수가 |K| 인지 본다(느리다).
#     CoverAbsent : 같은 판정을 분할로 한다. K-궤도 위에서 Gamma 의 원소 gamma (K 밖)마다 "궤도 x 와 gamma x 를 잇는" 연결성분 분할을 만들고,
#                   색칠이 어떤 분할의 블록마다 상수이면 gamma 가 고정한다. 모든 색칠이 그런 분할에 걸리면 안 나타난다(빠르다).
#     RunM 은 CoverAbsent 를 쓰고, 전역 변수 CHECK_SLOW := true 이면 AppearsPair 와 어긋날 때 Error 를 낸다.
#   K 나열: A 의 부분군 켤레류 K^ 마다 V x| K^ 안에서 V 의 여군(complement) 켤레류를 ComplementClassesRepresentatives 로 얻고,
#           N_Gamma(V x| K^) 의 작용으로 합친다.
#
# 점 i (1..2^m) = 벡터 vs[i] = 정수 i-1 의 비트. 점 1 = 영벡터. GL(m,2) 는 OnRight 로 작용한다.
#
# 실행: gap -A -q -o 4g 로 열고  m := 3; Read("작업폴더/mu_reps_m3.g"); Read("scripts/type_driven_absent.g"); RunM(3, "all");  (m = 2: 0.1초, m = 3: 2초, m = 4: 두 코어로 나눠 약 15분)
#       RunM(4, [22,30,37]) 처럼 닫힌 A 의 류 번호 목록을 줄 수도 있다(닫히지 않은 번호는 건너뛴다).
#
# 출력 (한 줄 = 한 기록, 공백으로 나눔):
#   A  ci  |A|  r  [A 의 0 아닌 벡터 위 궤도 크기]  |N_GL(A)|  nK  nClosed  nAbsent  nAbsentCoarse
#   K  ci  kk  |K|  k  [K 의 점 위 궤도 크기]  closed  absent  coarseClass
#   M  ci  n  궤도크기  i   (MUREPS 가 있을 때만) MUREPS 의 i 번째 mu(합 n, 지지가 F_2^m 을 생성, GL(m,2)-궤도의 크기 = 궤도크기)의 A_mu 가 이 류 ci 에 속한다
# ci = GL(m,2) 의 부분군 켤레류 번호(ConjugacyClassesSubgroups 순서; 같은 파일 안의 A, K, M 줄 사이에서만 뜻이 있고, 세션마다 같은 위수의 류들 사이의 순서가 바뀔 수 있다),
# kk = Gamma_A-켤레류 번호(역시 세션마다 다를 수 있다),
# nK = K ∩ V = 1 인 Gamma_A-켤레류 수, nClosed = 그 가운데 닫힌 것, nAbsent = 닫혔지만 안 나타나는 것,
# nAbsentCoarse = N_AGL(Gamma_A) = V x| N_GL(A) 의 켤레까지 합친 안 나타나는 류의 수(안 나타나는 K 에서만 계산한다).
#
# 2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.

if not IsBound(CHECK_SLOW) then CHECK_SLOW := false; fi;
# |Gamma|/|K| 가 이보다 크면 CoverAbsent 는 K 의 오른쪽 잉여류 대표원 전부를 훑는 대신 AppearsPair(정의 그대로)로 판정한다(m = 4 의 큰 류 134, 135, 137 에서만 해당).
if not IsBound(COVER_PAIR_ABOVE) then COVER_PAIR_ABOVE := 20000; fi;

vecOf := function(m, v)
  return List([0..m-1], j -> (QuoInt(v, 2^j) mod 2) * Z(2)^0);
end;

OrbSets := function(K, n2)
  return List(Orbits(K, [1..n2]), Set);
end;

SetOfMask := function(orbsK, mask)
  local s, i, k;
  s := [];
  k := Length(orbsK);
  for i in [1..k-1] do
    if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(s, orbsK[i+1]); fi;
  od;
  return Set(s);
end;

# K-불변 2-색칠 가운데 Stab_Gamma = K 인 것이 있나. 있으면 true (나타남).
AppearsPair := function(Gamma, K, orbsK)
  local k, szK, mask, set, tries, total;
  k := Length(orbsK);
  szK := Size(K);
  total := 2^(k-1);
  for tries in [1..Minimum(80, total-1)] do
    mask := Random(1, total-1);
    set := SetOfMask(orbsK, mask);
    if Size(Stabilizer(Gamma, set, OnSets)) = szK then return true; fi;
  od;
  for mask in [1..total-1] do
    set := SetOfMask(orbsK, mask);
    if Size(Stabilizer(Gamma, set, OnSets)) = szK then return true; fi;
  od;
  return false;
end;

ClosedInGroup := function(Gamma, K, orbsK)
  local S, O;
  S := Gamma;
  for O in orbsK do S := Stabilizer(S, O, OnSets); od;
  return Size(S) = Size(K);
end;

FindRoot := function(parent, x)
  while parent[x] <> x do parent[x] := parent[parent[x]]; x := parent[x]; od;
  return x;
end;

# 군 C (점 위 순열군) 의 켤레 불변량: (위수, 궤도 크기 목록, 원소들의 (위수, 고정점 수) 목록)
ConjInvariant := function(C, n2)
  return [Size(C), SortedList(List(Orbits(C, [1..n2]), Length)),
          SortedList(List(Elements(C), g -> [Order(g), n2 - NrMovedPoints(g)]))];
end;

# comps 를 W 안의 켤레류 대표 목록이라 하고, 원소 목록 elts (W 를 정규화) 가 서로 옮기는 류를 합친다 (불변량이 같은 것끼리만 켤레 검사)
MergeByElements := function(n2, W, comps, elts)
  local parent, sigs, i, j, g, C, sc, ri, rj;
  parent := [1..Length(comps)];
  sigs := List(comps, C -> ConjInvariant(C, n2));
  for g in elts do
    for i in [1..Length(comps)] do
      C := comps[i]^g;
      sc := ConjInvariant(C, n2);
      for j in [1..Length(comps)] do
        if sigs[j] = sc then
          ri := FindRoot(parent, i); rj := FindRoot(parent, j);
          if ri <> rj and IsConjugate(W, C, comps[j]) then parent[ri] := rj; fi;
        fi;
      od;
    od;
  od;
  return List([1..Length(comps)], i -> FindRoot(parent, i));
end;

# 덮개 판정: K 의 모든 2-색칠이 Gamma 의 어떤 원소 gamma (K 밖) 가 고정하는가. 그렇다면 true (안 나타남), 아니면 false (나타남).
# 무작위 색칠 300개가 모두 덮이고 K-궤도가 26개를 넘으면 fail (미정; 실제로는 일어나지 않았다).
# K-궤도 위의 분할 P_gamma = {orbit(x), orbit(gamma x)} 로 합친 연결성분. 색칠이 P_gamma 의 블록마다 상수일 때만 gamma 가 고정한다.
# K\Gamma 의 오른쪽 잉여류 대표원만 보면 충분하다 (<K, gamma> 가 같다).
CoverAbsent := function(Gam, K, orbsK, n2)
  local k, orbOf, i, x, parts, g, parent, r1, r2, roots, minimal, p, q, refines, ok, g2, c, mask, total, tries, covered,
        trans, nonDiscrete, rt, sorted;
  k := Length(orbsK);
  # 큰 Gamma: (1) 안정화군이 K 인 색칠의 Gamma-궤도는 크기가 |Gamma|/|K| 인 서로 다른 색칠들이므로 |Gamma|/|K| > 2^n2 이면 그런 색칠이 없다(안 나타남).
  #           (2) |Gamma|/|K| > COVER_PAIR_ABOVE 이면 K 의 잉여류 대표원이 너무 많아 분할 판정이 느리므로 정의 그대로(AppearsPair)로 판정한다.
  if Size(Gam) / Size(K) > 2^n2 then return true; fi;
  if Size(Gam) / Size(K) > COVER_PAIR_ABOVE then return not AppearsPair(Gam, K, orbsK); fi;
  # 먼저 무작위 K-불변 색칠 몇 개를 정의 그대로 시험한다(안정화군 위수 = |K| 이면 나타남). 나타나는 K 는 대부분 여기서 끝난다.
  if k >= 2 then
    for tries in [1..20] do
      mask := Random(1, 2^(k-1) - 1);
      c := Set(Concatenation(List([1..k-1], i -> function() if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then return orbsK[i+1]; else return []; fi; end())));
      if Size(Stabilizer(Gam, c, OnSets)) = Size(K) then return false; fi;
    od;
  fi;
  orbOf := [];
  for i in [1..k] do for x in orbsK[i] do orbOf[x] := i; od; od;
  parts := [];
  trans := RightTransversal(Gam, K);
  for g in trans do
    parent := [1..k];
    for x in [1..n2] do
      r1 := orbOf[x]; while parent[r1] <> r1 do r1 := parent[r1]; od;
      r2 := orbOf[x^g]; while parent[r2] <> r2 do r2 := parent[r2]; od;
      if r1 < r2 then parent[r2] := r1; elif r2 < r1 then parent[r1] := r2; fi;
    od;
    roots := List([1..k], function(i) local r; r := i; while parent[r] <> r do r := parent[r]; od; return r; end);
    nonDiscrete := false;
    for i in [1..k] do if roots[i] <> i then nonDiscrete := true; break; fi; od;
    if nonDiscrete then AddSet(parts, roots); fi;
  od;
  # 가장 고운 분할만 남긴다: 병합 수 d (= k - 블록 수) 가 작은 것부터 보고, 이미 남긴 분할 가운데 세분(refine)이 있으면 버린다.
  # (세분이면 d 가 더 작거나 같으므로 남긴 것만 견주어도 충분하다.)
  sorted := List(parts, q -> [Number([1..k], i -> q[i] <> i), q]);
  Sort(sorted);
  minimal := [];
  for q in List(sorted, x -> x[2]) do
    ok := true;
    for p in minimal do
      refines := true;
      for i in [1..k] do if q[p[i]] <> q[i] then refines := false; break; fi; od;
      if refines then ok := false; break; fi;
    od;
    if ok then Add(minimal, q); fi;
  od;
  # 색칠 c (c[1]=0): 어떤 minimal 분할의 블록마다 상수이면 덮임
  total := 2^(k-1);
  for tries in [1..Minimum(300, total-1)] do
    mask := Random(1, total-1);
    c := List([1..k], i -> function() if i = 1 then return 0; else return QuoInt(mask, 2^(i-2)) mod 2; fi; end());
    covered := false;
    for p in minimal do
      ok := true;
      for i in [1..k] do if c[p[i]] <> c[i] then ok := false; break; fi; od;
      if ok then covered := true; break; fi;
    od;
    if not covered then return false; fi;
  od;
  if k > 26 then return fail; fi;     # 무작위 색칠이 모두 덮였는데 색칠이 너무 많아 다 못 훑는다(미정)
  for mask in [1..total-1] do
    c := List([1..k], i -> function() if i = 1 then return 0; else return QuoInt(mask, 2^(i-2)) mod 2; fi; end());
    covered := false;
    for p in minimal do
      ok := true;
      for i in [1..k] do if c[p[i]] <> c[i] then ok := false; break; fi; od;
      if ok then covered := true; break; fi;
    od;
    if not covered then return false; fi;
  od;
  return true;
end;

# 한 류 A (GL(m,2) 의 부분군, 점 1..2^m 위의 순열군; 점 1 = 영벡터)에 대한 계산. A 가 닫혀 있지 않으면 fail, 아니면 K 의 류 수를 낸다.
#   P = GL(m,2) 의 점 위 순열군, V = 평행이동군, ci = 류 번호(표시용), muCls = RunM 이 구한 mu 대표의 류 번호 목록(없으면 [])
ProcessA := function(m, P, V, A, ci, muCls)
  local n2, orbsA, S, O, Gamma, ccA, cj, Kb, W, comps, Nrm, cls, Ks, K, orbsK, kk, isClosed, isAbs, nAbs, nClosed, lines,
        coarseCls, absFlags, t0, sizesA, sigs, parent, g, i, j, C, sc, ri, rj, absCoarse, absIdx;
  n2 := 2^m;
  orbsA := List(Orbits(A, [2..n2]), Set);
  S := P;
  for O in orbsA do S := Stabilizer(S, O, OnSets); od;
  if Size(S) <> Size(A) then return fail; fi;
  t0 := Runtime();
  Print("# START ci=", ci, " |A|=", Size(A), "\n");
  Gamma := ClosureGroup(V, A);
  if Size(Gamma) <> n2 * Size(A) then Error("Gamma order"); fi;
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
  Print("# stage K-list done ci=", ci, " nK=", Length(Ks), " t=", Runtime() - t0, "\n");
  nAbs := 0; nClosed := 0; lines := []; absFlags := [];
  for kk in [1..Length(Ks)] do
    K := Ks[kk];
    orbsK := OrbSets(K, n2);
    isClosed := ClosedInGroup(Gamma, K, orbsK);
    isAbs := false;
    if isClosed then
      nClosed := nClosed + 1;
      isAbs := CoverAbsent(Gamma, K, orbsK, n2);
      if isAbs = fail then Error("CoverAbsent 가 미정: ci=", ci, " kk=", kk); fi;
      if CHECK_SLOW and isAbs = AppearsPair(Gamma, K, orbsK) then Error("나타남 판정이 어긋남: ci=", ci, " kk=", kk); fi;
      if isAbs then nAbs := nAbs + 1; fi;
    fi;
    Add(absFlags, isAbs);
    Add(lines, [kk, Size(K), Length(orbsK), SortedList(List(orbsK, Length)), isClosed, isAbs]);
  od;
  # N_AGL(Gamma) = V:N_GL(A) 의 작용으로 안 나타나는 K 만 합친다 (평행이동은 Gamma 안에 있어 새 합침을 주지 않는다)
  absIdx := Filtered([1..Length(Ks)], i -> absFlags[i]);
  sigs := List(Ks, C -> [Size(C), SortedList(List(Orbits(C, [1..n2]), Length))]);
  parent := [1..Length(Ks)];
  for g in GeneratorsOfGroup(Normalizer(P, A)) do
    for i in absIdx do
      C := Ks[i]^g;
      sc := [Size(C), SortedList(List(Orbits(C, [1..n2]), Length))];
      for j in absIdx do
        if sigs[j] = sc then
          ri := FindRoot(parent, i); rj := FindRoot(parent, j);
          if ri <> rj and IsConjugate(Gamma, C, Ks[j]) then parent[ri] := rj; fi;
        fi;
      od;
    od;
  od;
  coarseCls := List([1..Length(Ks)], i -> FindRoot(parent, i));
  absCoarse := Set(List(absIdx, i -> coarseCls[i]));
  sizesA := SortedList(List(orbsA, Length));
  Print("A ", ci, " ", Size(A), " ", Length(orbsA), " ", sizesA, " ", Size(Normalizer(P, A)), " ", Length(Ks), " ", nClosed, " ", nAbs, " ", Length(absCoarse), "\n");
  for i in [1..Length(muCls)] do
    if muCls[i] = ci then Print("M ", ci, " ", MUREPS[i][1], " ", MUREPS[i][2], " ", i, "\n"); fi;
  od;
  for i in lines do
    Print("K ", ci, " ", i[1], " ", i[2], " ", i[3], " ", i[4], " ", Length(Filtered([i[5]], x -> x)), " ",
          Length(Filtered([i[6]], x -> x)), " ", coarseCls[i[1]], "\n");
  od;
  Print("# t(ms)=", Runtime() - t0, "\n");
  return Length(Ks);
end;

# m 에 대한 점 위 순열군 P = GL(m,2) 와 평행이동군 V 를 만든다.
GroupsOfM := function(m)
  local n2, vs, hom, P, trs, V;
  n2 := 2^m;
  vs := List([0..n2-1], v -> vecOf(m, v));
  hom := ActionHomomorphism(GL(m, 2), vs, OnRight);
  P := Image(hom);
  trs := List(IdentityMat(m, GF(2)), e -> Permutation(e, vs, function(v, w) return v + w; end));
  V := Group(trs);
  return rec(vs := vs, hom := hom, P := P, V := V);
end;

RunM := function(m, cisArg)
  local cis, n2, G, P, V, AGLg, ccP, ci, A, muCls, bySize, sz, rr, mu, S2, found, c, i, totalPairs, res;
  n2 := 2^m;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  AGLg := ClosureGroup(V, P);
  Reset(GlobalMersenneTwister, 1);       # 난수원을 고정한다. 그래도 류 번호(ConjugacyClassesSubgroups 의 순서)가 세션마다 같다는 보장은 없다(같은 위수의 류들의 순서가 바뀐 적이 있다)
  ccP := ConjugacyClassesSubgroups(P);
  if cisArg = "all" then cis := [1..Length(ccP)]; else cis := cisArg; fi;
  # mu 대표(MUREPS, scripts/type_driven_mu_orbits.py 가 만든다)마다 A_mu 가 속한 류를 같은 세션의 ccP 번호로 구한다.
  # 번호는 세션마다 달라질 수 있어 따로 돌린 분류와 합치지 않는다.
  muCls := [];
  if IsBound(MUREPS) then
    bySize := [];
    for i in [1..Length(ccP)] do
      sz := Size(Representative(ccP[i]));
      if not IsBound(bySize[sz]) then bySize[sz] := []; fi;
      Add(bySize[sz], i);
    od;
    for rr in MUREPS do
      mu := Concatenation([0], rr[3]);
      S2 := Stabilizer(P, mu, Permuted);
      if Size(S2) * rr[2] <> Size(P) then Error("궤도-안정화군 공식이 어긋남"); fi;
      found := fail;
      if IsBound(bySize[Size(S2)]) then
        for c in bySize[Size(S2)] do
          if IsConjugate(P, S2, Representative(ccP[c])) then found := c; break; fi;
        od;
      fi;
      Add(muCls, found);
    od;
  fi;
  Print("# m=", m, " |GL|=", Size(P), " classes=", Length(ccP), " |AGL|=", Size(AGLg), "\n");
  totalPairs := 0;
  for ci in cis do
    A := Representative(ccP[ci]);
    res := ProcessA(m, P, V, A, ci, muCls);
    if res <> fail then totalPairs := totalPairs + res; fi;
  od;
  Print("# totalPairs=", totalPairs, "\n");
end;

# 주어진 부분군 A (GroupsOfM(m).P 의 부분군)만 계산한다. 족을 시험할 때 쓴다. ci 는 표시용 이름.
RunA := function(m, A, ci)
  local G;
  G := GroupsOfM(m);
  if not IsSubgroup(G.P, A) then Error("A 가 GL(m,2) 의 부분군이 아님"); fi;
  return ProcessA(m, G.P, G.V, A, ci, []);
end;
