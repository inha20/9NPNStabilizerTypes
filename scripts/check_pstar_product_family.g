# scripts/check_pstar_product_family.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (19): K = GL(r,2)^t (V = U + ... + U 위의 블록 대각, m = t r)의 점검.
# t = 2는 명제 KR의 K_r이다. 줄 "PRD ..."마다 경우 [t, r, cmax]에 대해 다음을 센다.
#   (1) AGL(m,2)에서 K_r의 궤도(0 포함)의 크기와 닫힘(모든 K-궤도를 집합으로 제자리에 두는 원소가 K뿐인가).
#   (2) N_A(K)의 위수와 이것이 K-궤도 위에 만드는 치환군의 위수, 구별수 D.
#   (3) f: 0을 뺀 K-궤도의 합집합 W 전부에서 GL(m,2) 안의 집합 안정화군이 K인 W의 수.
#   (4) c: 부류가 cmax개 이하인 K-궤도의 분할마다 부류를 모두 제자리에 두는 AGL(m,2)의 원소 수를 세어 K의 위수와 같은 분할(곧 Stab_Gamma = K인 색칠)을 찾고 그 최소 부류 수.
#       cmax가 궤도 수와 같으면 모든 분할을 시험한 것이다. cmax보다 부류가 많은 분할은 시험하지 않는다(최소 부류 수가 cmax 이하이면 c는 정확하다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g scripts/check_pstar_product_family.g < /dev/null
# 경우를 바꾸려면 -c 'CASES := [[2, 2, 4]]; Read("scripts/check_pstar_product_family.g");'처럼 CASES를 먼저 정한다. 정하지 않으면 [[2, 2, 4], [2, 3, 4], [2, 4, 4], [3, 2, 3]]이고 약 15초 걸린다.
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(CASES) then CASES := [[2, 2, 4], [2, 3, 4], [2, 4, 4], [3, 2, 3]]; fi;
F := GF(2);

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

DistNumber := function(Q, k)
  local c, f, q, ok;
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

RunTR := function(t, r, cmax)
  local m, allv, pos0, G, gensL, gensT, Gam, A0, gl, blk, Kgens, Kperm, orbs, k, S, o, NA, imgs, Q, nz, fcount, sub, W, parts, best, hits, P, Sg, B, tag;
  m := t*r; tag := Concatenation("t=", String(t), " r=", String(r));
  allv := Elements(F^m);
  pos0 := Position(allv, Zero(F^m));
  G := GL(m, 2);
  gensL := List(GeneratorsOfGroup(G), g -> Permutation(g, allv, OnRight));
  gensT := List([1..m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
  Gam := Group(Concatenation(gensL, gensT));
  A0 := Stabilizer(Gam, pos0, OnPoints);
  gl := GL(r, 2);
  blk := function(g, which)
    local M, i, j;
    M := IdentityMat(m, F);
    for i in [1..r] do for j in [1..r] do
      M[(which-1)*r+i][(which-1)*r+j] := g[i][j];
    od; od;
    return ImmutableMatrix(F, M);
  end;
  Kgens := Concatenation(List([1..t], w -> List(GeneratorsOfGroup(gl), g -> blk(g, w))));
  Kperm := Group(List(Kgens, g -> Permutation(g, allv, OnRight)));
  orbs := List(Orbits(Kperm, [1..Length(allv)]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  k := Length(orbs);
  Print("PRD ", tag, " m=", m, " |K|=", Size(Kperm), " K-궤도 크기 ", List(orbs, Length), "\n");
  S := Gam;
  for o in orbs do S := Stabilizer(S, o, OnSets); od;
  Print("PRD ", tag, " 닫힘: 모든 K-궤도를 고정하는 AGL의 원소 수 ", Size(S), " K와 같다: ", Size(S) = Size(Kperm), "\n");
  NA := Normalizer(A0, Kperm);
  imgs := List(GeneratorsOfGroup(NA), g -> PermList(List([1..k], i -> First([1..k], j -> orbs[i][1]^g in orbs[j]))));
  Q := Group(imgs, ());
  Print("PRD ", tag, " |N_A(K)|=", Size(NA), " |N_A(K)/K|=", Size(NA)/Size(Kperm), " K-궤도 위 치환군의 위수 ", Size(Q), " 구별수 D=", DistNumber(Q, k), "\n");
  nz := Filtered([1..k], i -> not pos0 in orbs[i]);
  fcount := 0;
  for sub in Combinations(nz) do
    W := Union(orbs{sub});
    if Size(Stabilizer(A0, W, OnSets)) = Size(Kperm) then fcount := fcount + 1; fi;
  od;
  Print("PRD ", tag, " 0을 뺀 K-궤도 ", Length(nz), "개, K-불변 W ", 2^Length(nz), "개 가운데 Stab_A(W) = K인 것의 수 f = ", fcount, "\n");
  parts := SetPartitionsUpTo([1..k], cmax);
  best := infinity; hits := [];
  for P in parts do
    Sg := Gam;
    for B in P do Sg := Stabilizer(Sg, Union(orbs{B}), OnSets); od;
    if Size(Sg) = Size(Kperm) then
      Add(hits, P);
      if Length(P) < best then best := Length(P); fi;
    fi;
  od;
  Print("PRD ", tag, " 부류 ", cmax, "개 이하인 K-궤도의 분할 ", Length(parts), "개 가운데 Stab = K인 것 ", Length(hits), "개, 최소 부류 수 c = ", best, "\n");
  if Length(hits) <= 12 then for P in hits do Print("PRD ", tag, "   ", P, "\n"); od; else Print("PRD ", tag, "   (처음 3개) ", hits{[1..3]}, "\n"); fi;
end;

for cs in CASES do RunTR(cs[1], cs[2], cs[3]); od;
Print("PRD 끝\n");
QUIT_GAP(0);
