# scripts/check_linear_w2_direct.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (14): H = Y (x) GL(2,2) <= GL(6,2)(Y <= GL(3,2), b = 6, 점 63개)를 처음부터 만들어 닫힘, N_G(H), D_lin, c_lin을 G = GL(6,2) 안의 안정자군만으로 센다.
# 보조정리 TS′, OW나 정련 증명서를 쓰지 않는다(scripts/search_linear_b6.g의 방법 YZ와 독립인 점검이다). 점이 63개라 모든 색칠을 훑는다.
# 닫힘 cl(H) = 각 H-궤도를 집합으로 하나씩 제자리에 두는 G의 원소 전체, N_G(H) = 궤도 분할의 안정자군(H가 닫혔을 때), D_lin = N/H가 궤도 위에서 갖는 구별수,
# c_lin = G 안 안정자군이 정확히 H인 색칠의 최소 색 수(색칠은 H-궤도의 색칠이면 충분하다: H가 안정자군에 들어야 하므로).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g scripts/check_linear_w2_direct.g < /dev/null (YORD: Y의 위수, 기본 0이면 모든 류; Y의 켤레류마다 한 줄, (|Y|, 궤도 크기) 순으로 번호; 20초쯤)
SizeScreen([100000, 24]);
if not IsBound(YORD) then YORD := 0; fi;
if not IsBound(CMAX) then CMAX := 4; fi;
F := GF(2);
vecs := Filtered(Elements(F^6), v -> not IsZero(v));
npts := Length(vecs);
G := Action(GL(6, 2), vecs, OnRight);
Kr := function(a, b)
  return KroneckerProduct(a, b);
end;
IZ := IdentityMat(2, F);
IY := IdentityMat(3, F);
zg := GeneratorsOfGroup(GL(2, 2));
ccl := ConjugacyClassesSubgroups(GL(3, 2));
results := [];
for i in [1 .. Length(ccl)] do
  Y := Representative(ccl[i]);
  if YORD <> 0 and Size(Y) <> YORD then continue; fi;
  gens := Concatenation(List(GeneratorsOfGroup(Y), y -> Kr(y, IZ)), List(zg, z -> Kr(IY, z)));
  H := Group(List(gens, g -> Permutation(g, vecs, OnRight)));
  orbs := List(Orbits(H, [1 .. npts]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  k := Length(orbs);
  # 닫힘
  cl := G;
  for o in orbs do cl := Stabilizer(cl, o, OnSets); od;
  closed := Size(cl) = Size(H);
  N := Stabilizer(G, Set(orbs), OnSetsDisjointSets);
  A := Action(N, orbs, OnSets);
  nh := Size(N) / Size(cl);
  # 구별수 D: N/cl이 k개 궤도 위에서 갖는 구별수
  Dnum := fail;
  for d in [1 .. k] do
    if Dnum = fail then
      if Size(A) = 1 then Dnum := 1; break; fi;
      for col in Tuples([1 .. d], k) do
        if Size(Stabilizer(A, col, Permuted)) = 1 then Dnum := d; break; fi;
      od;
    fi;
  od;
  # c_lin: 색 수 d = 2, 3, ...에서 안정자군이 H인 색칠이 있는가(모든 색칠을 훑는다; 색 이름 순열은 첫 등장 순서로 정규화해 건너뛴다)
  cnum := fail;
  if closed then
    for d in [2 .. CMAX] do
      found := false;
      for col in Tuples([1 .. d], k) do
        # 첫 등장 순서가 1, 2, ..., d의 순서가 아니면 건너뛴다(색 이름만 다른 같은 분할)
        mx := 0; ok := true;
        for x in col do
          if x > mx + 1 then ok := false; break; fi;
          if x = mx + 1 then mx := x; fi;
        od;
        if not ok or mx < d then continue; fi;
        st := G;
        for c in [1 .. d - 1] do
          pts := Union(orbs{Filtered([1 .. k], j -> col[j] = c)});
          if Size(st) > Size(H) then st := Stabilizer(st, pts, OnSets); fi;
        od;
        if Size(st) = Size(H) then found := true; break; fi;
      od;
      if found then cnum := d; break; fi;
    od;
  fi;
  Add(results, [[Size(Y), List(orbs, Length)],
    Concatenation(" |Y|=", String(Size(Y)), " ", StructureDescription(Y), " |H|=", String(Size(H)), " k=", String(k), " 궤도크기=", String(List(orbs, Length)),
                  " 닫힘=", String(closed), " |N/H|=", String(nh), " D=", String(Dnum), " c=", String(cnum))]);
od;
# GAP이 켤레류를 늘어놓는 순서는 실행마다 달라질 수 있으므로 (|Y|, 궤도 크기) 순으로 정렬해 번호를 매긴다
SortBy(results, r -> r[1]);
for i in [1 .. Length(results)] do Print("W2 직접 Y#", i, results[i][2], "\n"); od;
Print("W2 끝\n");
