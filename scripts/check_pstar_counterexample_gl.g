# scripts/check_pstar_counterexample_gl.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 닫힌 A = GL(2r,2)에서 D = 1인데 안 나타나는 닫힌 K의 점검(노트 3절 "일반 n (7)" (파)의 (18); 추측 P*와 추측 R의 반례).
# 반례의 꼴: U = F_2^r, V = U + U (m = 2r), K = { diag(g, g) * s^e : g in GL(r,2), e in {0,1} } (s는 두 성분을 맞바꾸는 행렬; K = GL(r,2) x C_2).
# 이 꼴은 서브 에이전트 P4가 찾았고 이 코드는 서브 에이전트의 코드를 보지 않고 정의에서 새로 짠 것이다.
# 줄 "CE ..."마다 다음을 센다.
#   (1) K-궤도의 크기와 0이 아닌 고정 벡터의 수.
#   (2) 닫힘: 모든 K-궤도를 집합으로 제자리에 두는 GL(2r,2)의 원소 전체의 위수와 K와의 같음.
#   (3) |N_GL(K)| (= |K|이면 D = 1).
#   (4) K-궤도의 합집합 W 전부에 대해 GL(2r,2) 안의 집합 안정화군의 위수와 K와의 같음(Stab = K인 W의 수가 0이면 P*의 결론이 서지 않는다).
#   (5) 구간 [K, GL]: K-궤도의 분할마다 그 블록을 모두 제자리에 두는 닫힌 군의 위수(닫힌 군은 궤도 분할이 정하므로 이것이 구간 전부이다).
#   (6) 부분군 A' = Stab_GL(O_1 u O_2)에서의 K: A'-궤도의 크기와 K의 지수(A'-궤도가 K-궤도 둘 이하의 합집합이므로 명제 W로 K는 A'에서 나타난다).
#   (7) 필요한 색의 수 c: AGL(2r,2)에서 X = F_2^(2r)의 K-궤도(0 포함)의 분할마다 색 부류를 모두 제자리에 두는 원소의 수를 세어 K의 위수와 같은 분할의 최소 부류 수.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c 'RLIST := [2, 3, 4]; COLLIST := [2, 3, 4]; Read("scripts/check_pstar_counterexample_gl.g");' < /dev/null
#   RLIST: r의 목록(기본 [2, 3, 4]; m = 2r; r = 2는 궤도 크기가 3, 6, 6으로 둘이 같아 D = 2이다). COLLIST: (7)을 돌릴 r의 목록(기본 [2, 3, 4]).
# 한계: 점검한 r은 2, 3, 4뿐이고 일반 r은 노트의 손 증명(정리 CE)에 맡긴다. 이 반례가 m = 6에서 가장 작은 것인지(m <= 5는 닫힌 A 전부에서 없음)와 다른 닫힌 A에도 반례가 있는지는 이 코드가 말하지 않는다.
SizeScreen([200, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(RLIST) then RLIST := [2, 3, 4]; fi;
if not IsBound(COLLIST) then COLLIST := [2, 3, 4]; fi;

SetPartitionsOf := function(items)
  local parts, rec_;
  parts := [];
  rec_ := function(cur, rest)
    local b, i;
    if Length(rest) = 0 then Add(parts, List(cur, ShallowCopy)); return; fi;
    b := rest[1];
    for i in [1..Length(cur)] do
      Add(cur[i], b); rec_(cur, rest{[2..Length(rest)]}); Remove(cur[i]);
    od;
    Add(cur, [b]); rec_(cur, rest{[2..Length(rest)]}); Remove(cur);
  end;
  rec_([], items);
  return parts;
end;

CheckCE := function(r)
  local m, F, one, G, BlockDiag2, Swap, i, Kgens, K, vecs, hom, PG, PK, orbs, o, S, k, mask, W, st, nGood,
        parts, P, B, Sg, J3, orbsJ3, allv, gensL, gensT, Gam, PKx, orbsX, bestC, parts3;
  m := 2*r; F := GF(2); one := One(F);
  G := GL(m, 2);
  BlockDiag2 := function(g)
    local M, i, j;
    M := NullMat(m, m, F);
    for i in [1..r] do for j in [1..r] do
      M[i][j] := g[i][j]; M[r+i][r+j] := g[i][j];
    od; od;
    return ImmutableMatrix(F, M);
  end;
  Swap := NullMat(m, m, F);
  for i in [1..r] do Swap[i][r+i] := one; Swap[r+i][i] := one; od;
  Swap := ImmutableMatrix(F, Swap);
  Kgens := Concatenation(List(GeneratorsOfGroup(GL(r, 2)), BlockDiag2), [Swap]);
  K := Group(Kgens);
  Print("CE r=", r, " m=", m, " |GL(m,2)|=", Size(G), " |K|=", Size(K), "\n");
  vecs := Filtered(Elements(F^m), v -> not IsZero(v));
  hom := ActionHomomorphism(G, vecs, OnRight, "surjective");
  PG := Image(hom);
  PK := Image(hom, K);
  orbs := List(Orbits(PK, [1..Length(vecs)]), Set);
  SortBy(orbs, Length);
  k := Length(orbs);
  Print("CE r=", r, " K-궤도 크기 ", List(orbs, Length), " 0이 아닌 고정 벡터 수 ",
        Number(vecs, v -> ForAll(Kgens, g -> v*g = v)), "\n");
  S := PG;
  for o in orbs do S := Stabilizer(S, o, OnSets); od;
  Print("CE r=", r, " 닫힘: 모든 K-궤도를 고정하는 GL의 원소 수 ", Size(S), " K와 같다: ", S = PK,
        "  |N_GL(K)|=", Size(Normalizer(PG, PK)), "\n");
  nGood := 0;
  for mask in [0..2^k-1] do
    W := [];
    for i in [1..k] do
      if QuoInt(mask, 2^(i-1)) mod 2 = 1 then W := Union(W, orbs[i]); fi;
    od;
    st := Stabilizer(PG, W, OnSets);
    Print("CE r=", r, " W=궤도", Filtered([1..k], i -> QuoInt(mask, 2^(i-1)) mod 2 = 1),
          " |W|=", Length(W), " |Stab_GL(W)|=", Size(st), " K와 같다: ", st = PK, "\n");
    if st = PK then nGood := nGood + 1; fi;
  od;
  Print("CE r=", r, " Stab_GL(W) = K인 K-불변 W의 수 ", nGood, "\n");
  # 구간 [K, GL]: 분할마다 닫힌 군의 위수
  parts := SetPartitionsOf([1..k]);
  for P in parts do
    Sg := PG;
    for B in P do Sg := Stabilizer(Sg, Union(orbs{B}), OnSets); od;
    Print("CE r=", r, " 분할 ", P, " 블록을 모두 고정하는 군의 위수 ", Size(Sg), "\n");
  od;
  # 부분군 A' = Stab(O_1 u O_2)
  J3 := Stabilizer(PG, Union(orbs[1], orbs[2]), OnSets);
  orbsJ3 := List(Orbits(J3, [1..Length(vecs)]), Length);
  SortBy(orbsJ3, x -> x);
  Print("CE r=", r, " A'=Stab(O_1 u O_2): 위수 ", Size(J3), " A'-궤도 크기 ", orbsJ3, " [A':K]=", Size(J3)/Size(PK),
        " K는 A' 안에서 닫혔다: ", Size(Intersection(List(orbs, o -> Stabilizer(J3, o, OnSets)))) = Size(PK), "\n");
  # 필요한 색의 수
  if r in COLLIST then
    allv := Elements(F^m);
    gensL := List(GeneratorsOfGroup(G), g -> Permutation(g, allv, OnRight));
    gensT := List([1..m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
    Gam := Group(Concatenation(gensL, gensT));
    PKx := Group(List(Kgens, g -> Permutation(g, allv, OnRight)));
    orbsX := List(Orbits(PKx, [1..Length(allv)]), Set);
    SortBy(orbsX, Length);
    Print("CE r=", r, " X의 K-궤도 크기(0 포함) ", List(orbsX, Length), " |AGL|=", Size(Gam), "\n");
    parts3 := SetPartitionsOf([1..Length(orbsX)]);
    bestC := infinity;
    for P in parts3 do
      Sg := Gam;
      for B in P do Sg := Stabilizer(Sg, Union(orbsX{B}), OnSets); od;
      Print("CE r=", r, " 색 ", Length(P), "개 부류 ", P, " |Stab_AGL|=", Size(Sg), " K와 같다: ", Size(Sg) = Size(PKx), "\n");
      if Size(Sg) = Size(PKx) and Length(P) < bestC then bestC := Length(P); fi;
    od;
    Print("CE r=", r, " 필요한 색의 수 c = ", bestC, "\n");
  fi;
end;

for r in RLIST do CheckCE(r); od;
Print("CE 끝\n");
QUIT_GAP(0);
