# scripts/check_pstar_triangles_d2_m6.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (19): GL(6,2)의 닫힌 K 가운데 K-궤도가 0을 뺀 곳에서 셋이고 (A = GL에서) 좋은 W가 없는 "삼각형" 가운데 D >= 2인 것 둘을 정의에서 만들어 점검한다.
# 서브 에이전트 P4가 닫힌 2-궤도 군의 쌍 탐색에서 삼각형(f = 0)으로 보고한 유형이고, 이 코드는 그 코드를 보지 않고 정의에서 새로 짠 것이다.
#   K1 = GL(3,2) x GL(3,2) (V = U + U 위의 블록 대각; 궤도 크기 7, 7, 49).
#   K2 = < z^3, x -> x^4 > (GF(64) 위의 z는 원시원소; GammaL(1,64)의 위수 63인 부분군; 궤도 크기 21, 21, 21).
# 줄 "TRI ..."마다 다음을 센다.
#   (1) AGL(6,2)에서 K의 궤도(0 포함)의 크기와 닫힘(모든 K-궤도를 집합으로 제자리에 두는 원소가 K뿐인가).
#   (2) N_A(K)의 위수(A = GL(6,2), 점 0의 안정자군에서 계산; Fix(K) = 0이면 N_Gamma(K) = N_A(K)이다)와 N_A(K)가 K-궤도 위에 만드는 치환군 Q = N/K의 위수, 그리고 구별수 D(Q) (색을 최소 몇 개 쓰면 K-궤도의 색칠 가운데 Q의 비자명 원소가 모두 바꾸는 것이 있는가).
#   (3) f: 0을 뺀 K-궤도의 합집합 W 전부에서 GL(6,2) 안의 집합 안정화군이 K인 W의 수(0이면 "A 안에서 좋은 W가 없다"). (4) c: K-궤도의 분할마다 부류를 모두 제자리에 두는 AGL(6,2)의 원소 수를 세어 K의 위수와 같은 분할(곧 Stab_Gamma = K인 색칠)을 찾고 그 최소 부류 수.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g scripts/check_pstar_triangles_d2_m6.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
m := 6; F := GF(2);
allv := Elements(F^m);
pos0 := Position(allv, Zero(F^m));
G := GL(m, 2);
gensL := List(GeneratorsOfGroup(G), g -> Permutation(g, allv, OnRight));
gensT := List([1..m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
Gam := Group(Concatenation(gensL, gensT));
Print("TRI |AGL(6,2)|=", Size(Gam), "\n");

SetPartitionsUpTo := function(items, cmax)
  local parts, rec_;
  parts := [];
  rec_ := function(cur, rest)
    local b, i;
    if Length(rest) = 0 then Add(parts, List(cur, ShallowCopy)); return; fi;
    b := rest[1];
    for i in [1..Length(cur)] do
      Add(cur[i], b); rec_(cur, rest{[2..Length(rest)]}); Remove(cur[i]);
    od;
    if Length(cur) < cmax then
      Add(cur, [b]); rec_(cur, rest{[2..Length(rest)]}); Remove(cur);
    fi;
  end;
  rec_([], items);
  return parts;
end;

# 치환군 Q(점 1..k 위)의 구별수: 색 c개로 칠한 f : [1..k] -> [1..c] 가운데 Q의 비자명 원소가 모두 f를 바꾸는 것이 있는 최소 c.
DistNumber := function(Q, k)
  local c, f, q, ok, tuples, t;
  for c in [1..k] do
    for f in Tuples([1..c], k) do
      ok := true;
      for q in Elements(Q) do
        if not IsOne(q) and ForAll([1..k], i -> f[i^q] = f[i]) then ok := false; break; fi;
      od;
      if ok then return c; fi;
    od;
  od;
  return fail;
end;

Analyze := function(name, Kperm)
  local orbs, k, S, o, parts, P, Sg, B, best, hits, NA, Q, imgs, A0, nz, fcount, sub, W;
  orbs := List(Orbits(Kperm, [1..Length(allv)]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  k := Length(orbs);
  Print("TRI ", name, " |K|=", Size(Kperm), " K-궤도 크기 ", List(orbs, Length), "\n");
  S := Gam;
  for o in orbs do S := Stabilizer(S, o, OnSets); od;
  Print("TRI ", name, " 닫힘: 모든 K-궤도를 고정하는 AGL의 원소 수 ", Size(S), " K와 같다: ", Size(S) = Size(Kperm), "\n");
  NA := Normalizer(Stabilizer(Gam, pos0, OnPoints), Kperm);
  imgs := List(GeneratorsOfGroup(NA), g -> PermList(List([1..k], i -> First([1..k], j -> orbs[i][1]^g in orbs[j]))));
  Q := Group(imgs, ());
  Print("TRI ", name, " |N_A(K)|=", Size(NA), " |N_A(K)/K|=", Size(NA)/Size(Kperm), " K-궤도 위 치환군의 위수 ", Size(Q), " 구별수 D=", DistNumber(Q, k), "\n");
  A0 := Stabilizer(Gam, pos0, OnPoints);
  nz := Filtered([1..k], i -> not pos0 in orbs[i]);
  fcount := 0;
  for sub in Combinations(nz) do
    W := Union(orbs{sub});
    if Size(Stabilizer(A0, W, OnSets)) = Size(Kperm) then fcount := fcount + 1; fi;
  od;
  Print("TRI ", name, " 0을 뺀 K-궤도 ", Length(nz), "개, K-불변 W ", 2^Length(nz), "개 가운데 Stab_A(W) = K인 것의 수 f = ", fcount, "\n");
  parts := SetPartitionsUpTo([1..k], k);
  best := infinity; hits := [];
  for P in parts do
    Sg := Gam;
    for B in P do Sg := Stabilizer(Sg, Union(orbs{B}), OnSets); od;
    if Size(Sg) = Size(Kperm) then
      Add(hits, P);
      if Length(P) < best then best := Length(P); fi;
    fi;
  od;
  Print("TRI ", name, " K-궤도의 분할 ", Length(parts), "개 가운데 Stab = K인 것 ", Length(hits), "개, 최소 부류 수 c = ", best, "\n");
  for P in hits do Print("TRI ", name, "   ", P, "\n"); od;
end;

# K1 = GL(3,2) x GL(3,2) (블록 대각)
gl3 := GL(3, 2);
blk := function(g, which)
  local M, i, j;
  M := IdentityMat(m, F);
  for i in [1..3] do for j in [1..3] do
    if which = 1 then M[i][j] := g[i][j]; else M[3+i][3+j] := g[i][j]; fi;
  od; od;
  return ImmutableMatrix(F, M);
end;
K1gens := Concatenation(List(GeneratorsOfGroup(gl3), g -> blk(g, 1)), List(GeneratorsOfGroup(gl3), g -> blk(g, 2)));
K1 := Group(List(K1gens, g -> Permutation(g, allv, OnRight)));
Analyze("K1=GL(3,2)xGL(3,2)", K1);

# K2 = < z^3, x -> x^4 > in GammaL(1,64)
Ef := GF(64); z := PrimitiveElement(Ef); bas := CanonicalBasis(Ef);
toVec := x -> Coefficients(bas, x);
fromVec := v -> LinearCombination(bas, v);
p1 := PermList(List(allv, v -> Position(allv, toVec(z^3 * fromVec(v)))));
p2 := PermList(List(allv, v -> Position(allv, toVec(fromVec(v)^4))));
K2 := Group(p1, p2);
Analyze("K2=<z^3,x^4>", K2);
Print("TRI 끝\n");
QUIT_GAP(0);
