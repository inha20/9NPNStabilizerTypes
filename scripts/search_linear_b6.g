# scripts/search_linear_b6.g (Claude가 쓴 코드이고 저자 검토 전이다)
# b = 6의 표본 탐색: GL(6,2)의 닫힌 부분군 가운데 D_lin = 1인데 c_lin >= 3인 것(첫 예는 정리 CE의 K_3 = GL(3,2) x C_2)이 더 있는지 본다.
# 방법 SUB: 목록의 부분군 M(GL(6,2)의 부분군)을 이름으로 고르고, M의 부분군 켤레류 L마다 L의 궤도 분할의 닫힘 cl(L)을
#   (점 63개의 색칠 가운데 각 궤도를 제자리에 두는 원소들의 군) 만든다. cl(L)은 닫힌 군이고 L의 궤도 분할을 그대로 가진다.
#   같은 궤도 분할은 한 번만 계산한다. 궤도 수 k <= KMAX인 닫힌 군마다 N/H, D_lin, c_lin을 scripts/check_linear_recount.g의 함수로 센다.
# 방법 RAND: 부분공간, 두 부분공간의 합집합, 이차형식의 영점집합 등을 무작위로 골라 그 안정자군 둘 이상의 교집합을 만든다(닫힌 군).
# 이 탐색은 표본이다. 찾은 류의 수는 GL(6,2)의 닫힌 류의 수가 아니다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 6g -c "MODE := \"SUB\"; MNAME := \"T\";" scripts/search_linear_b6.g < /dev/null
#   MNAME: T(GL(3,2)와 GL(2,2)의 텐서곱, 차수 1008), D2((GL(3,2) x GL(3,2)).2, 부분공간 쌍 안정자군), GL28(GammaL(2,8)), GL64(GammaL(1,64)),
#   OP(O^+(6,2)), OM(O^-(6,2)), GL34(GammaL(3,4)), SP(Sp(6,2)), GU3(GU(3,2)), W3(GL(2,2) wr S_3), S6(좌표 치환), L24(GL(2,2) x GL(4,2)), L123(GL(2,2) x GL(3,2)),
#   SPM1, ..., SPM8(Sp(6,2)의 극대부분군 켤레류 대표 8개; Sp(6,2) 전체의 부분군 격자는 계산하지 않고 이 여덟 군의 격자를 쓴다)
# 바꿀 값: KMAX(기본 18), RTRY, EXLIM(scripts/check_linear_recount.g와 같은 뜻), STRICT(기본 false; true이면 열쇠에 N_G(H)의 위수를 더해 같은 열쇠 건너뜀을 줄인다), KBIG(기본 false; true이면 궤도 수가 KMAX를 넘는 류 가운데 N_G(H) = H인 것(D = 1)에 대해 부류의 합집합을 무작위로 BIGTRY(기본 300)개 뽑아 G 안 안정화군이 H인 것이 있는지 본다: 있으면 c = 2이다(정확). 없으면 "미정"이며 c >= 3이라는 뜻이 아니다. N/H가 자명하지 않은 류(D >= 2)는 2색과 3색에서 N/H의 안정자군이 자명하고 G 안 안정화군이 H인 색칠을 무작위로 BIGTRY개씩 찾는다: 2색에서 찾으면 c = D = 2, 3색에서 찾으면 c <= D + 1(정확)이며 못 찾으면 \"미정\"이다), KONLY(기본 false; true이면 궤도 수가 KMAX 이하인 류의 평가를 건너뛰고 KBIG 평가만 한다)
# b = 7, 8 확장(2026-12-27): 옵션 RBB(기본 6)로 b를 바꾼다. 예: gap -q -o 7g -c "RBB := 8; MODE := \"SUB\"; MNAME := \"T24\";" scripts/search_linear_b6.g < /dev/null (RBB를 주지 않으면 b = 6이고 동작은 확장 전과 같다).
#   추가한 MNAME: T24(GL(4,2)와 GL(2,2)의 텐서곱, b = 8, 위수 120960), T222(F_2^2의 세 번 텐서곱의 안정자군 GL(2,2) wr S_3, b = 8, 위수 1296), WR24(GL(2,2) wr S_4, b = 8, 위수 31104), GL216(GammaL(2,16), b = 8), GU4(GU(4,2), b = 8),
#   S9M(S_9가 F_2^9의 짝수 무게 부분공간에 작용, b = 8), SN, AN(좌표 치환 S_RBB, A_RBB), GAML(GammaL(1,2^RBB)), GOO(GO(0,RBB,2)), GOM1, ..., GOM8(GO(0,RBB,2)의 극대부분군 켤레류 대표; b = 7에서 O(7,2)).
#   MCONJ(옵션): 정수를 주면 그 시드로 M을 GL(RBB,2)의 무작위 켤레로 바꾼다(GAP 라이브러리가 M의 부분군 격자에서 오류를 낼 때 쓴다. 켤레는 같은 값을 준다). 출력은 notes/search_linear_b78_output.txt에 있다.
#   CLFROM, CLTO(옵션, 방법 SUB): 부분군 류 번호 범위만 훑는다(기본 1과 류의 수). 번호는 위수가 커지는 순서이고 같은 위수 안의 순서는 실행마다 다를 수 있다. 시간이 오래 걸리는 군(b = 8의 T24 전체는 80분쯤)을 나누어 돌리거나 한도에 걸린 실행의 뒤를 이을 때 쓴다. 나눈 실행마다 같은 궤도 분할을 한 번만 보는 규칙이 따로 적용된다. 번호 범위를 주고 VERBOSE := true로 돌리면 류마다 한 줄이 나온다.
# b = 9, 12 확장(2026-12-28): MNAME := "T33"은 GL(3,2)와 GL(3,2)의 텐서곱에 두 인자를 맞바꾸는 전치를 더한 군이다(b = 9, 위수 56448). 예: gap -q -o 7g -c "RBB := 9; MODE := \"SUB\"; MNAME := \"T33\"; KMAX := 9; CLFROM := 205; CLTO := 273; VERBOSE := true;" scripts/search_linear_b6.g < /dev/null (출력은 notes/search_linear_b9_output.txt).
# 방법 YZ(b = 12, RBB := 12; 노트 3절 (23)의 (13)): GL(4,2)의 부분군 켤레류 Y마다 H = Y (x) GL(3,2) <= GL(12,2)(V = F_2^4 (x) F_2^3)를 만들어 평가한다. 옵션 YM(기본 4), ZN(기본 3)(b = YM * ZN과 맞아야 한다; YM != ZN이고 둘 다 2 이상이면 된다. (14)에서는 YM < ZN인 (2, 3..6), (3, 4..6)과 ZN = 2인 (3, 2), (4, 2)도 썼다),
#   YFROM, YTO, YLIST(부분군 류 번호; 같은 위수 안의 번호는 실행마다 다를 수 있다), YORD와 YSIZES(Y의 위수와 H의 궤도 크기 목록을 주면 번호 대신 이것으로 류를 고른다), KMAX(기본 18; 이 방법에서는 12, 16, 70을 썼다).
#   닫힘, N_G(H), 색칠의 안정화군은 보조정리 TS′(w = 2이면 보조정리 TS)와 OW에 따라 T = GL(4,2) (x) GL(3,2) 안에서 먼저 구하고 G = GL(12,2) 안의 직접 계산은 "정련 증명서"(색의 쌍 개수로 분할을 거듭 정련해 H-궤도가 모두 갈리면 G 안 안정화군이 H이다)로 줄인다. 증명서가 안 나오는 색칠(G 안 직접 계산이 필요한 것)은 같은 색 수의 다른 색칠을 먼저 시험한 뒤로 미룬다(값은 바뀌지 않는다).
#   CSKIP(옵션, 기본 false): true이면 c를 세지 않고 |N/H|와 D만 센다(줄에 c=fail과 "미정"이 나온다).
#   NTONLY(옵션, 기본 false; 노트 3절 (23)의 (14)): true이면 궤도 크기 집합이 계수끼리 겹치는 류에서도 N_G(H)를 G 안이 아니라 T 안에서 구한다(G 안 계산은 k가 크면 몇 분에서 끝나지 않는 데까지 걸린다).
#     그 줄은 "N은T안"이 붙고 |N/H|와 D는 N_T(H)의 값이라 D_lin의 하한이다. c는 증명서가 보인 색칠에서 나온 상계이고 c = max(D, 2)이면 c_lin = c이다(c_lin >= D_lin >= D).
#   (23)의 (14)의 예: gap -q -o 6g -c "RBB := 12; MODE := \"YZ\"; YM := 3; ZN := 4; KMAX := 16; VERBOSE := true;" scripts/search_linear_b6.g < /dev/null (YM < ZN; 몇 초; 출력은 notes/search_linear_yz_shapes_output.txt).
#   예: gap -q -o 7g -c "RBB := 12; MODE := \"YZ\"; YM := 4; ZN := 3; YORD := 576; YSIZES := [21,42,84,504,672,756,2016]; KMAX := 12; VERBOSE := true;" scripts/search_linear_b6.g < /dev/null (출력은 notes/search_linear_yz_output.txt; 류 하나가 몇 초에서 한도 300초 넘게까지 걸린다).
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(MODE) then MODE := "SUB"; fi;
if not IsBound(MNAME) then MNAME := "T"; fi;
if not IsBound(KMAX) then KMAX := 18; fi;
if not IsBound(RTRY) then RTRY := 300; fi;
if not IsBound(EXLIM) then EXLIM := 400000; fi;
if not IsBound(STRICT) then STRICT := false; fi;
if not IsBound(KBIG) then KBIG := false; fi;
if not IsBound(KONLY) then KONLY := false; fi;
if not IsBound(BIGTRY) then BIGTRY := 300; fi;
if not IsBound(LIBPATH) then LIBPATH := "scripts/check_linear_recount.g"; fi;
LIBONLY := true;
if not IsBound(RBB) then RBB := 6; fi;
RB := RBB;
Read(LIBPATH);
Kr := KroneckerProduct;
I2 := IdentityMat(2, F);
I3 := IdentityMat(3, F);

BlockDiag := function(a, b)
  local n, m, M, i, j;
  n := Length(a); m := Length(b);
  M := NullMat(n + m, n + m, F);
  for i in [1 .. n] do for j in [1 .. n] do M[i][j] := a[i][j]; od; od;
  for i in [1 .. m] do for j in [1 .. m] do M[n + i][n + j] := b[i][j]; od; od;
  return M;
end;

# 행렬 목록 -> 점 63개 위의 순열군
PermGroupOf := function(mats)
  return Group(List(mats, m -> Permutation(m, vecs, OnRight)));
end;

MGroup := function(name)
  local gens, bas, fr, sw, i, j, mats, idx, mx, I4, a, b, g, sg, bv, sp, bs, v;
  if name = "T24" then
    I4 := IdentityMat(4, F);
    gens := Concatenation(List(GeneratorsOfGroup(GL(4, 2)), g -> Kr(g, I2)), List(GeneratorsOfGroup(GL(2, 2)), g -> Kr(I4, g)));
    return PermGroupOf(gens);
  elif name = "T33" then
    # GL(3,2)와 GL(3,2)의 텐서곱에 전치(두 인자 자리 바꿈)를 더한 군, b = 9, 위수 2 * 168^2
    gens := Concatenation(List(GeneratorsOfGroup(GL(3, 2)), g -> Kr(g, I3)), List(GeneratorsOfGroup(GL(3, 2)), g -> Kr(I3, g)));
    mx := NullMat(9, 9, F);
    for i in [0 .. 8] do mx[i + 1][3 * (i mod 3) + QuoInt(i, 3) + 1] := One(F); od;
    Add(gens, mx);
    return PermGroupOf(gens);
  elif name = "T222" then
    # F_2^2 (x) F_2^2 (x) F_2^2의 텐서 분해의 안정자군 (GL(2,2) wr S_3 꼴: 인자별 GL(2,2)와 인자 자리 바꿈)
    gens := [];
    for i in [1 .. 3] do
      for g in GeneratorsOfGroup(GL(2, 2)) do
        mats := [I2, I2, I2]; mats[i] := g;
        Add(gens, Kr(Kr(mats[1], mats[2]), mats[3]));
      od;
    od;
    for sw in [[2, 1, 3], [1, 3, 2]] do
      mx := NullMat(8, 8, F);
      for i in [0 .. 7] do
        idx := [QuoInt(i, 4), QuoInt(i, 2) mod 2, i mod 2];
        idx := idx{sw};
        mx[i + 1][4 * idx[1] + 2 * idx[2] + idx[3] + 1] := One(F);
      od;
      Add(gens, mx);
    od;
    return PermGroupOf(gens);
  elif name = "WR24" then
    # GL(2,2) wr S_4: 2차원 부분공간 넷의 직합 분해의 안정자군
    gens := [];
    for i in [1 .. 4] do
      for g in GeneratorsOfGroup(GL(2, 2)) do
        mx := IdentityMat(8, F);
        for a in [1 .. 2] do for b in [1 .. 2] do mx[2 * (i - 1) + a][2 * (i - 1) + b] := g[a][b]; od; od;
        Add(gens, mx);
      od;
    od;
    for sg in GeneratorsOfGroup(SymmetricGroup(4)) do
      mx := NullMat(8, 8, F);
      for i in [1 .. 4] do for a in [1 .. 2] do mx[2 * (i - 1) + a][2 * (i ^ sg - 1) + a] := One(F); od; od;
      Add(gens, mx);
    od;
    return PermGroupOf(gens);
  elif name = "GL216" then
    bas := Basis(GF(16));
    fr := List(bas, x -> Coefficients(bas, x ^ 2));
    gens := Concatenation(List(GeneratorsOfGroup(GL(2, 16)), g -> BlownUpMat(bas, g)), [BlockDiag(fr, fr)]);
    return PermGroupOf(gens);
  elif name = "GU4" then
    bas := Basis(GF(4));
    gens := List(GeneratorsOfGroup(GU(4, 2)), g -> BlownUpMat(bas, g));
    return PermGroupOf(gens);
  elif name = "S9M" then
    # S_9가 F_2^9의 짝수 무게 부분공간(8차원)에 작용
    bv := List([1 .. 8], i -> (IdentityMat(9, F)[i] + IdentityMat(9, F)[9]));
    sp := Subspace(F ^ 9, bv);
    bs := Basis(sp, bv);
    gens := List(GeneratorsOfGroup(SymmetricGroup(9)), sg -> List(bv, v -> Coefficients(bs, v * PermutationMat(sg, 9, F))));
    return PermGroupOf(gens);
  elif name = "SN" then
    return PermGroupOf(List(GeneratorsOfGroup(SymmetricGroup(RB)), s -> PermutationMat(s, RB, F)));
  elif name = "AN" then
    return PermGroupOf(List(GeneratorsOfGroup(AlternatingGroup(RB)), s -> PermutationMat(s, RB, F)));
  elif name = "GAML" then
    bas := Basis(GF(2 ^ RB));
    fr := List(bas, x -> Coefficients(bas, x ^ 2));
    gens := [BlownUpMat(bas, [[Z(2 ^ RB)]]), fr];
    return PermGroupOf(gens);
  elif name = "GOO" then
    return PermGroupOf(GeneratorsOfGroup(GO(0, RB, 2)));
  elif name = "T" then
    gens := Concatenation(List(GeneratorsOfGroup(GL(3, 2)), g -> Kr(g, I2)), List(GeneratorsOfGroup(GL(2, 2)), g -> Kr(I3, g)));
    return PermGroupOf(gens);
  elif name = "D2" then
    sw := NullMat(6, 6, F);
    for i in [1 .. 3] do sw[i][i + 3] := One(F); sw[i + 3][i] := One(F); od;
    gens := Concatenation(List(GeneratorsOfGroup(GL(3, 2)), g -> BlockDiag(g, I3)), List(GeneratorsOfGroup(GL(3, 2)), g -> BlockDiag(I3, g)), [sw]);
    return PermGroupOf(gens);
  elif name = "GL28" then
    bas := Basis(GF(8));
    fr := List(bas, x -> Coefficients(bas, x ^ 2));
    gens := Concatenation(List(GeneratorsOfGroup(GL(2, 8)), g -> BlownUpMat(bas, g)), [BlockDiag(fr, fr)]);
    return PermGroupOf(gens);
  elif name = "GL64" then
    bas := Basis(GF(64));
    fr := List(bas, x -> Coefficients(bas, x ^ 2));
    gens := [BlownUpMat(bas, [[Z(64)]]), fr];
    return PermGroupOf(gens);
  elif name = "GL34" then
    bas := Basis(GF(4));
    fr := List(bas, x -> Coefficients(bas, x ^ 2));
    gens := Concatenation(List(GeneratorsOfGroup(GL(3, 4)), g -> BlownUpMat(bas, g)), [BlockDiag(BlockDiag(fr, fr), fr)]);
    return PermGroupOf(gens);
  elif name = "GU3" then
    bas := Basis(GF(4));
    gens := List(GeneratorsOfGroup(GU(3, 2)), g -> BlownUpMat(bas, g));
    return PermGroupOf(gens);
  elif name = "W3" then
    # GL(2,2) wr S_3: 2차원 부분공간 셋의 직합 분해의 안정자군(순서 있는 분해를 자리 바꿈까지)
    mats := List(GeneratorsOfGroup(GL(2, 2)), g -> BlockDiag(BlockDiag(g, I2), I2));
    Append(mats, List(GeneratorsOfGroup(GL(2, 2)), g -> BlockDiag(BlockDiag(I2, g), I2)));
    Append(mats, List(GeneratorsOfGroup(GL(2, 2)), g -> BlockDiag(BlockDiag(I2, I2), g)));
    sw := NullMat(6, 6, F);
    for i in [1 .. 2] do sw[i][i + 2] := One(F); sw[i + 2][i] := One(F); sw[i + 4][i + 4] := One(F); od;
    Add(mats, sw);
    sw := NullMat(6, 6, F);
    for i in [1 .. 2] do sw[i][i + 2] := One(F); sw[i + 2][i + 4] := One(F); sw[i + 4][i] := One(F); od;
    Add(mats, sw);
    return PermGroupOf(mats);
  elif name = "S6" then
    return PermGroupOf([PermutationMat((1, 2), 6, F), PermutationMat((1, 2, 3, 4, 5, 6), 6, F)]);
  elif name = "L24" then
    gens := Concatenation(List(GeneratorsOfGroup(GL(2, 2)), g -> BlockDiag(g, IdentityMat(4, F))), List(GeneratorsOfGroup(GL(4, 2)), g -> BlockDiag(I2, g)));
    return PermGroupOf(gens);
  elif name = "L123" then
    gens := Concatenation(List(GeneratorsOfGroup(GL(2, 2)), g -> BlockDiag([[One(F)]], BlockDiag(g, I3))), List(GeneratorsOfGroup(GL(3, 2)), g -> BlockDiag([[One(F)]], BlockDiag(I2, g))));
    return PermGroupOf(gens);
  elif name = "OP" then
    return PermGroupOf(GeneratorsOfGroup(GO(1, 6, 2)));
  elif name = "OM" then
    return PermGroupOf(GeneratorsOfGroup(GO(-1, 6, 2)));
  elif name = "SP" then
    return PermGroupOf(GeneratorsOfGroup(Sp(6, 2)));
  elif Length(name) = 4 and name{[1 .. 3]} = "GOM" then
    idx := Int(name{[4]});
    mx := MaximalSubgroupClassReps(PermGroupOf(GeneratorsOfGroup(GO(0, RB, 2))));
    if idx = fail or idx < 1 or idx > Length(mx) then return fail; fi;
    return mx[idx];
  elif Length(name) = 4 and name{[1 .. 3]} = "SPM" then
    # Sp(6,2)의 극대부분군 켤레류 대표(번호 1..8; 번호 순서는 GAP의 MaximalSubgroupClassReps가 준다). Sp(6,2)의 진부분군은 모두 이 중 하나 안에 든다.
    idx := Int(name{[4]});
    mx := MaximalSubgroupClassReps(PermGroupOf(GeneratorsOfGroup(Sp(6, 2))));
    if idx = fail or idx < 1 or idx > Length(mx) then return fail; fi;
    return mx[idx];
  fi;
  return fail;
end;

# 닫힌 군 C(부류 parts)의 평가: N, N/H, D, c
EvalClosed := function(C, parts)
  local k, N, A, D, c, szs, t0;
  t0 := Runtime();
  k := Length(parts);
  szs := SortedList(List(parts, Length));
  N := Stabilizer(G, parts, OnSetsDisjointSets);
  A := Action(N, parts, OnSets);
  if Size(N) <> Size(A) * Size(C) then return fail; fi;
  D := DistNum(A, k);
  if D = fail then c := fail; else c := ClinNum(C, parts, A, D); fi;
  return rec(order := Size(C), k := k, sizes := szs, nh := Size(A), D := D, c := c, ms := Runtime() - t0);
end;

seenParts := [];
keySet := [];
bigKeys := [];
nbig := 0; nbigsame := 0; nbigD2 := 0; nbigD1 := 0; nbigfound := 0; nbigmiss := 0; nbigD2c2 := 0; nbigD2c3 := 0; nbigD2miss := 0;
# 궤도 수가 KMAX를 넘는 류의 평가(무작위 탐색만; 찾으면 정확하고 못 찾으면 "미정"이다):
#   N/H가 자명(D = 1): 부류의 합집합(2-색칠) 중 G 안 안정화군이 H인 것을 BIGTRY개까지 뽑아 찾는다. 찾으면 c = 2이다.
#   N/H가 자명하지 않음(D >= 2): N/H에서 안정자군이 자명하고 G 안 안정화군이 H인 d-색칠을 d = 2, 3에서 BIGTRY개까지 뽑아 찾는다.
#     d = 2에서 찾으면 c = D = 2이고, d = 3에서 찾으면 D <= c <= 3이므로 c <= D + 1이다(D >= 2이므로). 못 찾으면 "미정"이다(c가 크다는 뜻이 아니다).
BigOne := function(parts, tag)
  local k, C, N, A, key, hs, t, d, col, found, szs, dfound;
  k := Length(parts);
  C := FixAll(parts);
  N := Stabilizer(G, parts, OnSetsDisjointSets);
  szs := SortedList(List(parts, Length));
  key := [Size(C), Size(N), SortedList(List(parts, o -> [Length(o), Size(Stabilizer(G, o, OnSets))]))];
  if key in bigKeys then nbigsame := nbigsame + 1; return; fi;
  AddSet(bigKeys, key);
  nbig := nbig + 1;
  hs := Size(C);
  if Size(N) = hs then
    nbigD1 := nbigD1 + 1;
    found := false;
    for t in [1 .. BIGTRY] do
      col := List([1 .. k], i -> Random([1, 2]));
      if Size(GStabCol(parts, col, 2, hs)) = hs then found := true; break; fi;
    od;
    if found then nbigfound := nbigfound + 1;
    else
      nbigmiss := nbigmiss + 1;
      Print("B6 BIG ", MODE, " ", tag, " |H|=", hs, " k=", k, " 궤도크기=", szs, " |N/H|=1 D=1 합집합 ", BIGTRY, "개에서 c=2인 것을 못 찾음 미정\n");
    fi;
    return;
  fi;
  nbigD2 := nbigD2 + 1;
  A := Action(N, parts, OnSets);
  if Size(N) <> Size(A) * hs then Print("B6 오류: 핵 불일치(큰 k) ", tag, "\n"); return; fi;
  dfound := fail;
  for d in [2, 3] do
    if dfound = fail then
      for t in [1 .. BIGTRY] do
        col := List([1 .. k], i -> Random([1 .. d]));
        if Size(StabCol(A, col, d)) = 1 and Size(GStabCol(parts, col, d, hs)) = hs then dfound := d; break; fi;
      od;
    fi;
  od;
  if dfound = 2 then nbigD2c2 := nbigD2c2 + 1;
  elif dfound = 3 then nbigD2c3 := nbigD2c3 + 1;
  else
    nbigD2miss := nbigD2miss + 1;
    Print("B6 BIG ", MODE, " ", tag, " |H|=", hs, " k=", k, " 궤도크기=", szs, " |N/H|=", Size(A), " D>=2 2색과 3색 ", BIGTRY, "개씩에서 정확한 안정화군 H인 것을 못 찾음 미정\n");
  fi;
end;
nclass := 0; nclosed := 0; nskip := 0; nnew := 0; nflag := 0; nsamekey := 0;
dist := rec();
cd := rec();
if not IsBound(VERBOSE) then VERBOSE := false; fi;
# L의 궤도 분할이 처음이면 닫힘 C = cl(L)을 만들고, 열쇠가 새로우면 평가한다
ProcessOne := function(L, tag, isclosed)
  local parts, C, ev, key, ks, p, found, flag, s, dc;
  parts := SortedList(List(Orbits(L, [1 .. npts]), Set));
  if parts in seenParts then return; fi;
  AddSet(seenParts, parts);
  nclosed := nclosed + 1;
  if Length(parts) = 1 then return; fi;
  if Length(parts) > KMAX then nskip := nskip + 1; if KBIG then BigOne(parts, tag); fi; return; fi;
  if KONLY then return; fi;
  if isclosed then C := L; else C := FixAll(parts); fi;
  # 열쇠: C의 위수와, 부류마다 (크기, 그 부류의 G 안 안정자군의 위수)의 정렬 목록. 열쇠가 같은 닫힌 군은 같은 류로 센다(켤레 시험은 너무 느리다).
  key := [Size(C), SortedList(List(parts, o -> [Length(o), Size(Stabilizer(G, o, OnSets))]))];
  # STRICT := true이면 열쇠에 N_G(H)의 위수(궤도 분할의 안정자군의 위수)를 더한다(같은 열쇠 건너뜀의 위험을 줄인다; 더 느리다)
  if STRICT then Add(key, Size(Stabilizer(G, parts, OnSetsDisjointSets))); fi;
  if key in keySet then nsamekey := nsamekey + 1; return; fi;
  AddSet(keySet, key);
  ev := EvalClosed(C, parts);
  if ev = fail then Print("B6 오류: 핵 불일치 ", tag, "\n"); return; fi;
  nnew := nnew + 1;
  flag := "";
  if ev.D = fail or ev.c = fail then flag := " 미정";
  elif ev.D = 1 and ev.c >= 3 then flag := " 주의:D=1,c>=3";
  elif ev.c > ev.D + 1 then flag := " 주의:c>=D+2";
  fi;
  s := Concatenation(String(ev.D), ",", String(ev.c));
  if not IsBound(dist.(s)) then dist.(s) := 0; fi;
  dist.(s) := dist.(s) + 1;
  if ev.D <> fail and ev.c <> fail then
    dc := String(ev.c - ev.D);
    if not IsBound(cd.(dc)) then cd.(dc) := 0; fi;
    cd.(dc) := cd.(dc) + 1;
  fi;
  if flag <> "" then nflag := nflag + 1; fi;
  if flag <> "" or VERBOSE then
    Print("B6 ", MODE, " ", tag, " |H|=", ev.order, " k=", ev.k, " 궤도크기=", ev.sizes, " |N/H|=", ev.nh, " D=", ev.D, " c=", ev.c, flag, " ", ev.ms, " ms\n");
  fi;
end;

if MODE = "SUB" then
  M := MGroup(MNAME);
  if IsBound(MCONJ) then Reset(GlobalMersenneTwister, MCONJ); M := M ^ Random(G); fi;
  Print("B6 SUB ", MNAME, ": |M|=", Size(M), " 궤도=", SortedList(List(Orbits(M, [1 .. npts]), Length)), "\n");
  t0 := Runtime();
  cls := ConjugacyClassesSubgroups(M);
  Print("B6 SUB ", MNAME, ": 부분군 류 ", Length(cls), "개 (", Runtime() - t0, " ms)\n");
  if not IsBound(CLFROM) then CLFROM := 1; fi;
  if not IsBound(CLTO) then CLTO := Length(cls); fi;
  for i in [CLFROM .. Minimum(CLTO, Length(cls))] do
    nclass := nclass + 1;
    ProcessOne(Representative(cls[i]), Concatenation(MNAME, "#", String(i)), false);
  od;
  if KBIG then Print("B6 BIG 끝 ", MNAME, ": k > KMAX인 서로 다른 열쇠 ", nbig, "개(열쇠가 같아 건너뜀 ", nbigsame, "개): N/H 자명(D=1) ", nbigD1, "개 중 c=2를 찾음 ", nbigfound, "개, 못 찾음(미정) ", nbigmiss, "개; N/H 비자명(D>=2) ", nbigD2, "개 중 2색에서 찾음(c=D=2) ", nbigD2c2, "개, 3색에서 찾음(c<=3, c<=D+1) ", nbigD2c3, "개, 못 찾음(미정) ", nbigD2miss, "개\n"); fi;
  Print("B6 SUB 끝 ", MNAME, ": 부분군 류 ", nclass, "개, 서로 다른 궤도 분할 ", nclosed, "개, k > KMAX로 건너뜀 ", nskip, "개, 평가한 류 ", nnew, "개(열쇠가 같아 건너뜀 ", nsamekey, "개), 주의 ", nflag, "개; (D,c) 분포 ", dist, "; c-D 분포 ", cd, "\n");
fi;

if MODE = "YZ" then
  # 실험용: Y <= GL(YM,2)의 부분군 류 대표마다 H = Y (x) GL(ZN,2)를 만들어 평가한다(V = F_2^YM (x) F_2^ZN, b = YM * ZN, YM != ZN, 둘 다 2 이상).
  # 보조정리 TS′(i)(YM > ZN; ZN = 2이면 보조정리 TS(i)), TS″(YM < ZN): Stab_G(Seg) = T = GL(YM,2) (x) GL(ZN,2)이다(YM != ZN). H <= T이면 Seg는 H-궤도의 합이므로 닫힘은 T 안에서 구해도 같다.
  # 또 G 안의 안정자군은 T 안의 안정자군을 품으므로, T 안의 안정자군이 H보다 크면 G 안에서 따로 셀 필요가 없다.
  if not IsBound(CSKIP) then CSKIP := false; fi;
  # NTONLY := true이면 N_G(H)를 G 안에서 구하지 않고(궤도 크기 집합이 계수끼리 겹치는 류에서 G 안 계산은 k가 크면 끝나지 않는다) 언제나 T 안에서 구한다.
  #   그 류의 |N/H|와 D는 N_G(H) 대신 N_T(H) = N_G(H) 내 T 부분의 값이므로 D_lin의 하한이고(N_T(H) <= N_G(H)), 줄에 " N은T안"을 붙인다.
  #   c는 정련 증명서나 G 안 직접 계산이 보인 색칠에서 나온 상계이고, c = max(D, 2)가 나오면 c_lin = c이다(c_lin >= D_lin >= D).
  if not IsBound(NTONLY) then NTONLY := false; fi;
  if not IsBound(YM) then YM := 4; fi;
  if not IsBound(ZN) then ZN := 3; fi;
  IY := IdentityMat(YM, F); IZ := IdentityMat(ZN, F);
  zg := GeneratorsOfGroup(GL(ZN, 2));
  TT := Group(Concatenation(List(GeneratorsOfGroup(GL(YM, 2)), a -> Permutation(Kr(a, IZ), vecs, OnRight)), List(zg, z -> Permutation(Kr(IY, z), vecs, OnRight))));
  Print("B6 YZ: |T| = ", Size(TT), "\n");
  FixAll := function(parts)
    local st, c, ps;
    st := TT;
    ps := ShallowCopy(parts);
    SortBy(ps, Length);
    for c in ps do
      if Size(st) > 1 and Length(c) < npts then st := Stabilizer(st, c, OnSets); fi;
    od;
    return st;
  end;
  # 정련 증명서: 색 분할(점 집합들)을 "각 점 u의 쌍 (v, w), v + w = u가 (v의 부류, w의 부류)마다 몇 개인가"로 거듭 정련한다.
  # G의 원소 g가 색칠을 지키면 정련의 모든 단계의 부류를 하나씩 제자리에 둔다. 정련이 끝났을 때 부류가 H-궤도 k개와 같으면
  # g는 모든 궤도를 제자리에 두므로 g는 닫힘 cl(H) = H에 든다. 곧 G 안의 안정화군이 H이다(역은 아니다: 못 가르면 모른다).
  codeIdx := [];
  for p in [1 .. npts] do codeIdx[NumberFFVector(vecs[p], 2)] := p; od;
  MTABparts := fail; MTAB := fail;
  BuildM := function(parts)
    local k, orbOf, i, p, u, w, M, row, q;
    k := Length(parts);
    orbOf := [];
    for i in [1 .. k] do for p in parts[i] do orbOf[p] := i; od; od;
    M := [];
    for i in [1 .. k] do
      u := vecs[parts[i][1]];
      row := List([1 .. k], a -> List([1 .. k], b -> 0));
      for p in [1 .. npts] do
        w := NumberFFVector(vecs[p] + u, 2);
        if w <> 0 then
          q := codeIdx[w];
          row[orbOf[p]][orbOf[q]] := row[orbOf[p]][orbOf[q]] + 1;
        fi;
      od;
      Add(M, row);
    od;
    return M;
  end;
  RefineSeparates := function(parts, M, col)
    local k, c, vals, ncl, sig, i, a, b, prof, keys, changed;
    k := Length(parts);
    c := ShallowCopy(col);
    repeat
      vals := Set(c);
      c := List(c, x -> Position(vals, x));
      ncl := Length(vals);
      if ncl = k then return true; fi;
      sig := [];
      for i in [1 .. k] do
        prof := List([1 .. ncl], A -> List([1 .. ncl], B -> 0));
        for a in [1 .. k] do for b in [1 .. k] do
          prof[c[a]][c[b]] := prof[c[a]][c[b]] + M[i][a][b];
        od; od;
        Add(sig, [c[i], prof]);
      od;
      keys := Set(sig);
      changed := Length(keys) > ncl;
      c := List(sig, s -> Position(keys, s));
    until not changed;
    return false;
  end;
  nref := 0; nheavy := 0; ncache := 0;
  # 색칠 시험을 두 번에 나눈다: 처음에는 G 안 직접 계산이 필요한 색칠을 미뤄 두고(CHEAPMODE) T 안 시험과 정련 증명서만 쓴다.
  # 같은 색 수에서 그렇게 증명서가 나오면 거기서 끝내고, 안 나오면 미뤄 둔 색칠을 비용이 작은 것부터 G 안에서 센다(값은 바뀌지 않는다).
  CHEAPMODE := false; DEFER := []; DEFERSEEN := rec();
  # G 안에서 직접 센다: 색마다 점 집합과 그 보수 가운데 작은 쪽을 쓰고(집합의 안정자군은 보수의 것과 같다) 작은 집합부터 안정화한다
  GStabColH := function(parts, col, d, stop)
    local sets, c, pts, st, s;
    sets := [];
    for c in [1 .. d - 1] do
      pts := Union(parts{Filtered([1 .. Length(col)], i -> col[i] = c)});
      if Length(pts) > 0 and Length(pts) < npts then
        if 2 * Length(pts) > npts then pts := Difference([1 .. npts], pts); fi;
        Add(sets, pts);
      fi;
    od;
    SortBy(sets, Length);
    st := G;
    for s in sets do
      st := Stabilizer(st, s, OnSets);
      if Size(st) = stop then return st; fi;
    od;
    return st;
  end;
  CACHEparts := fail; CACHE := rec();
  GStabCol := function(parts, col, d, stop)
    local st, c, pts, key, cc, r;
    # 같은 분할 위의 같은 색칠(색 이름을 바꾼 것 포함)은 한 번만 센다
    if not (CACHEparts = parts) then CACHEparts := parts; CACHE := rec(); fi;
    cc := List(col, x -> x);
    if d = 2 and Length(cc) > 0 and cc[1] = 2 then cc := List(cc, x -> 3 - x); fi;
    key := Concatenation(String(d), ":", JoinStringsWithSeparator(List(cc, String), ","));
    if IsBound(CACHE.(key)) then ncache := ncache + 1; return CACHE.(key); fi;
    st := TT;
    for c in [1 .. d - 1] do
      pts := Union(parts{Filtered([1 .. Length(col)], i -> col[i] = c)});
      if Length(pts) > 0 and Length(pts) < npts then st := Stabilizer(st, pts, OnSets); fi;
    od;
    if Size(st) > stop then CACHE.(key) := st; return st; fi;
    if not (MTABparts = parts) then MTAB := BuildM(parts); MTABparts := parts; fi;
    if RefineSeparates(parts, MTAB, col) then nref := nref + 1; CACHE.(key) := st; return st; fi;
    if CHEAPMODE then
      if not IsBound(DEFERSEEN.(key)) then DEFERSEEN.(key) := true; Add(DEFER, [ShallowCopy(col), d]); fi;
      return TT;
    fi;
    nheavy := nheavy + 1;
    r := GStabColH(parts, col, d, stop);
    CACHE.(key) := r;
    return r;
  end;
  # 색칠을 G 안에서 세는 비용의 가늠: 색마다 점 집합과 보수 가운데 작은 쪽의 크기의 합
  CostOf := function(parts, col, d)
    local c, n, s;
    s := 0;
    for c in [1 .. d - 1] do
      n := Sum(List(Filtered([1 .. Length(col)], i -> col[i] = c), i -> Length(parts[i])));
      s := s + Minimum(n, npts - n);
    od;
    return s;
  end;
  ClinNumYZ := function(H, parts, A, D)
    local c, r, hs, items, x;
    if Size(H) = Size(G) then return 1; fi;
    hs := Size(H);
    for c in [Maximum(2, D) .. Length(parts)] do
      DEFER := []; DEFERSEEN := rec(); CHEAPMODE := true;
      r := ClinHas(H, parts, A, c);
      CHEAPMODE := false;
      if r = true then return c; fi;
      items := ShallowCopy(DEFER);
      SortBy(items, x -> CostOf(parts, x[1], x[2]));
      for x in items do
        if Size(GStabCol(parts, x[1], x[2], hs)) = hs then return c; fi;
      od;
      if r = fail then return fail; fi;
    od;
    return Length(parts);
  end;
  # 계수(텐서 계수) 1, 3인 점의 T-궤도: 계수 1 = Seg, 계수 3 = 가장 큰 궤도(계수는 1, ..., Minimum(YM, ZN))
  TOrbs := SortedList(List(Orbits(TT, [1 .. npts]), Set));
  RankOfPart := function(part)
    local i;
    for i in [1 .. Length(TOrbs)] do if part[1] in TOrbs[i] then return i; fi; od;
    return fail;
  end;
  nTN := 0; nGN := 0; nNT := 0;
  EvalClosed := function(C, parts)
    local k, N, A, D, c, szs, t0, types, bytype, sepr, i, t, ntflag;
    t0 := Runtime();
    ntflag := false;
    k := Length(parts);
    szs := SortedList(List(parts, Length));
    if Length(Set(szs)) = k then
      A := Group(());
      D := 1;
      if CSKIP then c := fail; else c := ClinNumYZ(C, parts, A, D); fi;
    else
      # 부류의 종류(T-궤도)마다 크기 집합이 서로 겹치지 않으면 N_G(H)는 크기를 보존하므로 종류를 보존하고 Seg를 제자리에 둔다.
      # 그러면 N <= Stab_G(Seg) = T이고 N은 T 안에서 구한다. 겹치면 G 안에서 직접 구한다.
      types := List(parts, RankOfPart);
      bytype := List(Set(types), t -> Set(List(Filtered([1 .. k], i -> types[i] = t), i -> Length(parts[i]))));
      sepr := true;
      for i in [1 .. Length(bytype)] do for t in [i + 1 .. Length(bytype)] do
        if Length(Intersection(bytype[i], bytype[t])) > 0 then sepr := false; fi;
      od; od;
      ntflag := false;
      if sepr then
        nTN := nTN + 1;
        N := Stabilizer(TT, parts, OnSetsDisjointSets);
      elif NTONLY then
        nNT := nNT + 1;
        ntflag := true;
        N := Stabilizer(TT, parts, OnSetsDisjointSets);
      else
        nGN := nGN + 1;
        N := Stabilizer(G, parts, OnSetsDisjointSets);
      fi;
      A := Action(N, parts, OnSets);
      if Size(N) <> Size(A) * Size(C) then return fail; fi;
      D := DistNum(A, k);
      if D = fail or CSKIP then c := fail; else c := ClinNumYZ(C, parts, A, D); fi;
    fi;
    return rec(order := Size(C), k := k, sizes := szs, nh := Size(A), D := D, c := c, nt := ntflag, ms := Runtime() - t0);
  end;
  ProcessOne := function(L, tag, isclosed)
    local parts, C, ev, key, flag, s, dc;
    parts := SortedList(List(Orbits(L, [1 .. npts]), Set));
    if parts in seenParts then return; fi;
    AddSet(seenParts, parts);
    nclosed := nclosed + 1;
    if Length(parts) = 1 then return; fi;
    if Length(parts) > KMAX then nskip := nskip + 1; return; fi;
    C := FixAll(parts);
    key := [Size(C), SortedList(List(parts, o -> [Length(o), Size(Stabilizer(TT, o, OnSets))]))];
    if key in keySet then nsamekey := nsamekey + 1; return; fi;
    AddSet(keySet, key);
    ev := EvalClosed(C, parts);
    if ev = fail then Print("B6 오류: 핵 불일치 ", tag, "\n"); return; fi;
    nnew := nnew + 1;
    flag := "";
    if ev.D = fail or ev.c = fail then flag := " 미정";
    elif ev.D = 1 and ev.c >= 3 then flag := " 주의:D=1,c>=3";
    elif ev.c > ev.D + 1 then flag := " 주의:c>=D+2";
    fi;
    s := Concatenation(String(ev.D), ",", String(ev.c));
    if not IsBound(dist.(s)) then dist.(s) := 0; fi;
    dist.(s) := dist.(s) + 1;
    if ev.D <> fail and ev.c <> fail then
      dc := String(ev.c - ev.D);
      if not IsBound(cd.(dc)) then cd.(dc) := 0; fi;
      cd.(dc) := cd.(dc) + 1;
    fi;
    if flag <> "" then nflag := nflag + 1; fi;
    if ev.nt then flag := Concatenation(flag, " N은T안"); fi;
    if flag <> "" or VERBOSE then
      Print("B6 ", MODE, " ", tag, " |H|=", ev.order, " k=", ev.k, " 궤도크기=", ev.sizes, " |N/H|=", ev.nh, " D=", ev.D, " c=", ev.c, flag, " ", ev.ms, " ms\n");
    fi;
  end;
  ccl := ConjugacyClassesSubgroups(GL(YM, 2));
  Print("B6 YZ: GL(", YM, ",2)의 부분군 류 ", Length(ccl), "개\n");
  if not IsBound(YFROM) then YFROM := 1; fi;
  if not IsBound(YTO) then YTO := Length(ccl); fi;
  if not IsBound(YLIST) then YLIST := [YFROM .. Minimum(YTO, Length(ccl))]; fi;
  # 류 번호는 같은 위수 안에서 실행마다 달라지므로, YORD(위수)와 YSIZES(H의 궤도 크기 목록)를 주면 번호 대신 이것으로 류를 고른다
  if IsBound(YORD) then
    YLIST := Filtered([1 .. Length(ccl)], i -> Size(Representative(ccl[i])) = YORD);
  fi;
  for i in YLIST do
    Y := Representative(ccl[i]);
    gens := Concatenation(List(GeneratorsOfGroup(Y), y -> Kr(y, IZ)), List(zg, z -> Kr(IY, z)));
    L := PermGroupOf(gens);
    if not IsBound(YSIZES) or SortedList(List(Orbits(L, [1 .. npts]), Length)) = YSIZES then
      nclass := nclass + 1;
      Print("B6 YZ 시작 Y#", i, " |Y|=", Size(Y), " ", StructureDescription(Y), "\n");
      ProcessOne(L, Concatenation("YZ", String(YM), String(ZN), "|Y|=", String(Size(Y)), "#", String(i)), false);
    fi;
  od;
  Print("B6 YZ 정련 증명서로 G 안 안정화군이 H임을 보인 색칠 ", nref, "개, 정련이 못 갈라 G에서 직접 센 색칠 ", nheavy, "개, 같은 색칠이라 다시 세지 않은 횟수 ", ncache, "회\n");
  Print("B6 YZ N(H)를 T 안에서 구한 류 ", nTN, "개, G 안에서 구한 류 ", nGN, "개");
  if NTONLY then Print(", 겹치는데 T 안에서만 구한 류(D는 하한) ", nNT, "개"); fi;
  Print("\n");
  Print("B6 YZ 끝: 류 ", nclass, "개, 서로 다른 궤도 분할 ", nclosed, "개, k > KMAX로 건너뜀 ", nskip, "개, 평가한 류 ", nnew, "개(열쇠가 같아 건너뜀 ", nsamekey, "개), 주의 줄 ", nflag, "개, (D,c) 분포 ", dist, "; c-D 분포 ", cd, "\n");
fi;

# ---- 방법 RAND ----
# 점 집합 라이브러리: 좌표 고정 위치의 부분공간, 부분공간 두 개의 합집합, 이차 영점집합, 세그레 다양체, 싱어 군 부분군의 잉여류 합
PtsOfSpan := function(vs)
  local V;
  V := Subspace(F ^ 6, vs);
  return SortedList(List(Filtered(Elements(V), x -> not IsZero(x)), x -> Position(vecs, x)));
end;

QuadSet := function(f)   # f: 함수 x -> GF(2) 값
  return SortedList(Filtered([1 .. npts], i -> IsZero(f(vecs[i]))));
end;

BuildLibrary := function()
  local lib, E, a, b, t, A, B, bas, z, ord, d, h, cos, j, S, seg, x, y, e, v, i, k;
  lib := [];
  E := IdentityMat(6, F);
  for a in [1 .. 5] do Add(lib, rec(name := Concatenation("부분공간", String(a)), set := PtsOfSpan(E{[1 .. a]}))); od;
  for a in [1 .. 5] do for b in [a .. 5] do for t in [0 .. a] do
    if a - t + b <= 6 and b >= t and not (t = a and a = b) then
      A := E{[1 .. a]};
      B := E{[a - t + 1 .. a - t + b]};
      Add(lib, rec(name := Concatenation("합집합(", String(a), ",", String(b), ",", String(t), ")"), set := Union(PtsOfSpan(A), PtsOfSpan(B))));
    fi;
  od; od; od;
  Add(lib, rec(name := "이차+", set := QuadSet(x -> x[1] * x[2] + x[3] * x[4] + x[5] * x[6])));
  Add(lib, rec(name := "이차-", set := QuadSet(x -> x[1] * x[2] + x[3] * x[4] + x[5] ^ 2 + x[5] * x[6] + x[6] ^ 2)));
  Add(lib, rec(name := "이차원뿔", set := QuadSet(x -> x[1] * x[2] + x[3] * x[4] + x[5] ^ 2)));
  Add(lib, rec(name := "이차원뿔2", set := QuadSet(x -> x[1] * x[2] + x[3] ^ 2 + x[4] ^ 2)));
  seg := [];
  for x in [[1, 0], [0, 1], [1, 1]] do
    for y in [[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 1]] do
      v := Concatenation(x[1] * y, x[2] * y) * One(F);
      Add(seg, Position(vecs, v));
    od;
  od;
  Add(lib, rec(name := "세그레", set := SortedList(seg)));
  bas := Basis(GF(64));
  z := Z(64);
  for d in [3, 7, 9, 21] do
    h := z ^ (63 / d);
    for k in [1, 2] do
      S := [];
      for j in [0 .. k - 1] do
        cos := List([0 .. d - 1], i -> z ^ j * h ^ i);
        Append(S, List(cos, c -> Position(vecs, Coefficients(bas, c))));
      od;
      if Length(S) < 63 then Add(lib, rec(name := Concatenation("싱어", String(d), "x", String(k)), set := SortedList(S))); fi;
    od;
  od;
  return lib;
end;

if MODE = "RAND" then
  if not IsBound(SEED) then SEED := 1; fi;
  if not IsBound(TBUDGET) then TBUDGET := 900; fi;
  Reset(GlobalMersenneTwister, SEED);
  lib := BuildLibrary();
  Print("B6 RAND 라이브러리 ", Length(lib), "개: ", List(lib, r -> Concatenation(r.name, ":", String(Length(r.set)))), "\n");
  t0 := Runtime();
  iter := 0;
  while Runtime() - t0 < TBUDGET * 1000 do
    iter := iter + 1;
    dep := Random([2, 2, 3]);
    H := G;
    tag := "";
    for i in [1 .. dep] do
      r := Random(lib);
      g := Random(G);
      if Size(H) > 1 then H := Stabilizer(H, OnSets(r.set, g), OnSets); fi;
      tag := Concatenation(tag, r.name, "/");
    od;
    nclass := nclass + 1;
    if Size(H) > 1 then ProcessOne(H, Concatenation("R", String(iter), ":", tag), true); fi;
    if iter mod 500 = 0 then Print("B6 RAND 진행: 시도 ", iter, "번, 류 ", nnew, "개(열쇠가 같아 건너뜀 ", nsamekey, "개), 주의 ", nflag, "개, ", QuoInt(Runtime() - t0, 1000), "초\n"); fi;
  od;
  if KBIG then Print("B6 BIG 끝 RAND: k > KMAX인 서로 다른 열쇠 ", nbig, "개(열쇠가 같아 건너뜀 ", nbigsame, "개): N/H 자명(D=1) ", nbigD1, "개 중 c=2를 찾음 ", nbigfound, "개, 못 찾음(미정) ", nbigmiss, "개; N/H 비자명(D>=2) ", nbigD2, "개 중 2색에서 찾음(c=D=2) ", nbigD2c2, "개, 3색에서 찾음(c<=3, c<=D+1) ", nbigD2c3, "개, 못 찾음(미정) ", nbigD2miss, "개\n"); fi;
  Print("B6 RAND 끝: 시도 ", iter, "번, 서로 다른 궤도 분할 ", nclosed, "개, k > KMAX로 건너뜀 ", nskip, "개, 평가한 류 ", nnew, "개(열쇠가 같아 건너뜀 ", nsamekey, "개), 주의 ", nflag, "개; (D,c) 분포 ", dist, "; c-D 분포 ", cd, "\n");
fi;
