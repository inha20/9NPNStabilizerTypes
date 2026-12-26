# scripts/check_hyperplane_family.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (16)의 초평면 족을 정의에서 확인한다.
# V = F_2^m = W ⊕ <e> (dim W = m - 1 >= 2), Γ = AGL(m,2), K = {L : L e = e, L W = W} ≅ GL(m-1,2), χ0 = 1_W, S = Stab_Γ(W).
# 확인하는 것: (가) K 의 궤도 {0}, {e}, W∖0, e+(W∖0) 와 K 가 Γ 에서 닫힘, K ∩ V = 1; (나) |N_Γ(K) : K|;
#   (다) |S| = 2^(2(m-1)) |K|; (라) K 와 S 사이의 부분군 개수, 그 가운데 닫힌 것, 닫힌 덮개(닫힌 군들의 극소원소)와 각 덮개가 합치는 K-궤도(지지집합);
#   (마) Stab_S(o) = K 인 K-궤도 o(좋은 궤도)의 개수; (바) K 가 나타나는가(K-궤도의 합집합 U 가운데 Stab_Γ(U) = K 인 것이 있는가).
# 줄 "HYP m=.. ..." 하나를 m 마다 낸다. 기대: |N:K| = 2, 닫힌 덮개 둘, 지지집합이 겹치지 않음, 좋은 궤도 0개. 나타남은 m = 3 에서 거짓, m >= 4 에서 참이다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'MLIST := [3,4,5]; Read("scripts/check_hyperplane_family.g"); QUIT_GAP(0);' < /dev/null
# 한계: m = 3, 4, 5 만 돌렸다. m >= 6 은 IntermediateSubgroups 가 무거울 수 있어 돌리지 않았다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(MLIST) then MLIST := [3, 4, 5]; fi;

HypRun := function(M)
  local vs, n, mats, Gam, zero, ep, Wset, K, orbs, k, ClosureOf, Ncl, S, inter, closedIdx, covers, i, H, oH, merged, sup,
        good, U, present, subsets, Kcl, Vgrp, cl, supOk;
  vs := Elements(GF(2)^M);
  n := Length(vs);
  mats := GeneratorsOfGroup(GL(M, 2));
  Gam := Group(Concatenation(
    List(mats, g -> PermList(List(vs, v -> Position(vs, v * g)))),
    List(Basis(GF(2)^M), t -> PermList(List(vs, v -> Position(vs, v + t))))));
  zero := Position(vs, Zero(vs[1]));
  ep := Position(vs, Basis(GF(2)^M)[M]);
  Wset := Filtered([1..n], i -> IsZero(vs[i][M]));
  K := Stabilizer(Stabilizer(Stabilizer(Gam, zero), ep), Wset, OnSets);
  orbs := List(Orbits(K, [1..n]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  k := Length(orbs);
  ClosureOf := function(orbl)
    local Hc, oo;
    Hc := Gam;
    for oo in orbl do Hc := Stabilizer(Hc, oo, OnSets); od;
    return Hc;
  end;
  Kcl := ClosureOf(orbs);
  Vgrp := Group(List(Basis(GF(2)^M), t -> PermList(List(vs, v -> Position(vs, v + t)))));
  Ncl := Normalizer(Gam, K);
  S := Stabilizer(Gam, Wset, OnSets);
  Print("HYP m=", M, " |Γ|=", Size(Gam), " |K|=", Size(K), " (=|GL(", M-1, ",2)|: ", Size(K) = Size(GL(M-1, 2)), ")",
        " K-궤도 ", List(orbs, Length), " k=", k, " K 닫힘=", Size(Kcl) = Size(K), " K∩V=1: ", Size(Intersection(K, Vgrp)) = 1,
        " |N_Γ(K):K|=", Size(Ncl) / Size(K), " |S|=", Size(S), " (=2^(2(m-1))|K|: ", Size(S) = 2^(2*(M-1)) * Size(K), ")\n");
  inter := IntermediateSubgroups(S, K).subgroups;
  closedIdx := Filtered([1..Length(inter)], i -> Size(ClosureOf(List(Orbits(inter[i], [1..n]), Set))) = Size(inter[i]));
  Print("HYP m=", M, " K 와 S 사이 부분군 ", Length(inter), "개(위수 ", List(inter, Size), "), 닫힌 것 ", Length(closedIdx), "개(위수 ", List(inter{closedIdx}, Size), ")\n");
  # 닫힌 덮개: 닫힌 중간군들과 S 의 극소원소
  cl := Concatenation(inter{closedIdx}, [S]);
  covers := Filtered(cl, H1 -> not ForAny(cl, H2 -> Size(H2) < Size(H1) and IsSubgroup(H1, H2)));
  sup := [];
  for H in covers do
    oH := List(Orbits(H, [1..n]), Set);
    merged := Filtered([1..k], i -> not orbs[i] in oH);
    Add(sup, merged);
    Print("HYP m=", M, " 닫힌 덮개 위수 ", Size(H), " H-궤도 ", List(oH, Length), " 합치는 K-궤도 번호 ", merged, " (크기 ", List(orbs{merged}, Length), ")\n");
  od;
  supOk := Length(covers) = 2 and Intersection(sup[1], sup[2]) = [];
  good := Filtered([1..k], i -> Size(Stabilizer(S, orbs[i], OnSets)) = Size(K));
  # 나타남: K-궤도의 진부분집합 합집합 U 가운데 Stab_Γ(U) = K 인 것
  present := false;
  for subsets in Combinations([1..k]) do
    if Length(subsets) = 0 or Length(subsets) = k then continue; fi;
    U := Union(orbs{subsets});
    if Size(Stabilizer(Gam, U, OnSets)) = Size(K) then present := true; break; fi;
  od;
  Print("HYP m=", M, " 닫힌 덮개 ", Length(covers), "개, 지지집합이 겹치지 않음=", supOk, ", 좋은 K-궤도 ", Length(good), "개, K 나타남=", present, "\n");
end;

for i in MLIST do HypRun(i); od;
