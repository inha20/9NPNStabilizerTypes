# scripts/check_pstar_triangle_complements.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (19): m = 6의 삼각형 K(0을 고정하는 닫힌 군) 셋의 V-보수군을 모두 만들어 고정점 없는 짝이 닫히는지 본다.
#   K1 = GL(3,2) x GL(3,2) (블록 대각), KCE = 정리 CE의 K (r = 3; diag(g,g)와 맞바꿈), K2 = < z^3, x -> x^4 > <= GammaL(1,64).
# 방법: V:K = <평행이동 전체, K>에서 V의 보수군 켤레류의 대표를 GAP의 ComplementClassesRepresentatives로 얻고, 보수군 C마다 AGL(6,2)에서
#   (1) X = F_2^6 위 C-궤도와 고정점 수, (2) 닫힘(모든 C-궤도를 집합으로 고정하는 AGL의 원소가 C뿐인가),
#   (3) 닫혔으면 N_AGL(C)의 위수, 구별수 D와 부류 수 c(궤도의 분할 15개를 모두 시험)를 센다.
# 보수군은 궤도 크기 목록의 사전순으로 번호를 붙인다(GAP이 돌려주는 순서는 실행마다 다르다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g scripts/check_pstar_triangle_complements.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
m := 6; F := GF(2);
allv := Elements(F^m);
pos0 := Position(allv, Zero(F^m));
G6 := GL(m, 2);
gensL := List(GeneratorsOfGroup(G6), g -> Permutation(g, allv, OnRight));
gensT := List([1..m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
Gam := Group(Concatenation(gensL, gensT));
TT := Group(gensT);
Print("FPF |Gam|=", Size(Gam), "\n");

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

AnalyzeC := function(name, C)
  local orbs, k, S, o, NG, imgs, Q, parts, best, hits, P, Sg, B, fix, D;
  orbs := List(Orbits(C, [1..Length(allv)]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  k := Length(orbs);
  fix := Number(orbs, o -> Length(o) = 1);
  Print("FPF ", name, " |C|=", Size(C), " 궤도 크기 ", List(orbs, Length), " 고정점 ", fix, "\n");
  S := Gam;
  for o in orbs do S := Stabilizer(S, o, OnSets); od;
  Print("FPF ", name, " 닫힘: 궤도를 모두 고정하는 AGL의 원소 수 ", Size(S), " C와 같다: ", Size(S) = Size(C), "\n");
  if Size(S) <> Size(C) then return; fi;
  NG := Normalizer(Gam, C);
  imgs := List(GeneratorsOfGroup(NG), g -> PermList(List([1..k], i -> First([1..k], j -> orbs[i][1]^g in orbs[j]))));
  Q := Group(imgs, ());
  D := DistNumber(Q, k);
  Print("FPF ", name, " |N_Gam(C)|=", Size(NG), " |N/C|=", Size(NG)/Size(C), " Q의 위수 ", Size(Q), " 구별수 D=", D, "\n");
  if k > 7 then Print("FPF ", name, " 궤도 수 ", k, " 가 커서 c 생략\n"); return; fi;
  parts := SetPartitionsUpTo([1..k], k);
  best := infinity; hits := [];
  for P in parts do
    Sg := Gam;
    for B in P do Sg := Stabilizer(Sg, Union(orbs{B}), OnSets); od;
    if Size(Sg) = Size(C) then Add(hits, P); if Length(P) < best then best := Length(P); fi; fi;
  od;
  Print("FPF ", name, " 분할 ", Length(parts), "개 가운데 Stab = C인 것 ", Length(hits), "개, c = ", best, "\n");
end;

DoComplements := function(name, Kperm)
  local G, comps, i;
  G := ClosureGroup(TT, Kperm);
  comps := ComplementClassesRepresentatives(G, TT);
  SortBy(comps, C -> SortedList(List(Orbits(C, [1..Length(allv)]), Length)));
  Print("FPF ", name, " |V:K|=", Size(G), " 보수군 켤레류 ", Length(comps), "\n");
  for i in [1..Length(comps)] do
    AnalyzeC(Concatenation(name, " 보수군#", String(i)), comps[i]);
  od;
end;

blk := function(g, which, r)
  local M, i, j;
  M := IdentityMat(m, F);
  for i in [1..r] do for j in [1..r] do
    if which = 1 then M[i][j] := g[i][j]; else M[r+i][r+j] := g[i][j]; fi;
  od; od;
  return ImmutableMatrix(F, M);
end;
gl3 := GL(3, 2);
K1 := Group(List(Concatenation(List(GeneratorsOfGroup(gl3), g -> blk(g, 1, 3)), List(GeneratorsOfGroup(gl3), g -> blk(g, 2, 3))), g -> Permutation(g, allv, OnRight)));
DoComplements("K1=GL3xGL3", K1);

# CE group r=3: diag(g,g) s^eps
CEgens := List(GeneratorsOfGroup(gl3), g -> ImmutableMatrix(F, BlockMatrix([[1,1,g],[2,2,g]], 2, 2)));
swapM := ImmutableMatrix(F, BlockMatrix([[1,2,IdentityMat(3,F)],[2,1,IdentityMat(3,F)]], 2, 2));
Kce := Group(List(Concatenation(CEgens, [swapM]), g -> Permutation(g, allv, OnRight)));
DoComplements("KCE r=3", Kce);

# K2 cyclic 63
Ef := GF(64); z := PrimitiveElement(Ef); bas := CanonicalBasis(Ef);
toVec := x -> Coefficients(bas, x);
fromVec := v -> LinearCombination(bas, v);
p1 := PermList(List(allv, v -> Position(allv, toVec(z^3 * fromVec(v)))));
p2 := PermList(List(allv, v -> Position(allv, toVec(fromVec(v)^4))));
K2 := Group(p1, p2);
DoComplements("K2=<z^3,x^4>", K2);
Print("FPF 끝\n");
QUIT_GAP(0);
