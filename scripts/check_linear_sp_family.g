# scripts/check_linear_sp_family.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 명제 SP(H_s = Sp(2s,2) (x) C_2 <= GL(4s,2), s >= 2는 닫혔고 D_lin = 1, c_lin = 3)의 증명이 쓰는 사실을 s = 2, 3(b = 8, 12)에서 확인한다.
# V = X (x) W, X = F_2^m (m = 2s), W = F_2^2이고 벡터 v의 성분 2i-1, 2i가 (x_i, y_i)이다(v = x (x) e_1 + y (x) e_2). B는 Sp(m,2)가 보존하는 교대형식이고 f(x, y) = B(x, y)이다.
# 확인하는 것: (1) H_s의 궤도가 네 개이고 크기가 (2^m - 1) x (1, 2, 2^(m-1) - 2, 2^(m-1))이다. 궤도는 각각 대각선 D = {(x, x)}, 축 A = {(x, 0), (0, x)},
#   P0 = {f = 0인 계수 2 벡터}, P1 = {f = 1}과 같다. (2) 증명에 쓰는 H_s 밖의 원소들 g_a = (a, (a^*)^-1), r_C (D를 점별로 고정하는 직교군 원소), S_3의 3-순환이
#   각각 집합 A와 P1, D와 P1, P0와 P1을 보존하고 H_s에 들지 않는다. (3) 이차형식 f의 값이 계수 1 벡터에서 0이다.
#   이 스크립트는 증명의 한 단계(안정자군이 H_s보다 큼)를 구체적 원소로 보는 점검이며 G 안 안정자군 전체를 계산하지 않는다(b = 8에서 전체 계산은 scripts/check_linear_tensor_b8.g).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g scripts/check_linear_sp_family.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
F := GF(2);
Kr := KroneckerProduct;
swp := [[0, 1], [1, 0]] * One(F);
cyc := [[0, 1], [1, 1]] * One(F);
E11 := [[1, 0], [0, 0]] * One(F);
E22 := [[0, 0], [0, 1]] * One(F);

RunOne := function(m)
  local I2, Im, Y, ygens, B, Binv, vecs, npts, P, H, orbs, szs, want, fval, xpart, ypart, isDelta, isAx, isP1, setD, setA, setP1, setP0,
        ok, a, b, ga, g, S, Cp, rC, S3gens, i, j, tmp, rkOK, pos, inSet, cnt, f0, rk1, isInH, allpts, sw, cy, T;
  I2 := IdentityMat(2, F);
  Im := IdentityMat(m, F);
  Y := Sp(m, 2);
  ygens := GeneratorsOfGroup(Y);
  B := InvariantBilinearForm(Y).matrix;
  Binv := B ^ -1;
  vecs := NormedRowVectors(F ^ (2 * m));
  npts := Length(vecs);
  P := m -> Permutation(m, vecs, OnRight);
  H := Group(Concatenation(List(ygens, y -> P(Kr(y, I2))), [P(Kr(Im, swp))]));
  Print("SPF m=", m, ": |H|=", Size(H), " (= 2 |Sp(m,2)| = ", 2 * Size(Y), ": ", Size(H) = 2 * Size(Y), ") 점 ", npts, "개\n");
  # 좌표 읽기
  xpart := v -> List([1 .. m], i -> v[2 * i - 1]);
  ypart := v -> List([1 .. m], i -> v[2 * i]);
  fval := v -> xpart(v) * B * ypart(v);
  setD := Filtered([1 .. npts], i -> xpart(vecs[i]) = ypart(vecs[i]));
  setA := Filtered([1 .. npts], i -> IsZero(xpart(vecs[i])) or IsZero(ypart(vecs[i])));
  setP1 := Filtered([1 .. npts], i -> fval(vecs[i]) = One(F));
  setP0 := Difference([1 .. npts], Union(setD, setA, setP1));
  orbs := SortedList(List(Orbits(H, [1 .. npts]), Set));
  szs := SortedList(List(orbs, Length));
  want := SortedList(List([1, 2, 2 ^ (m - 1) - 2, 2 ^ (m - 1)], t -> t * (2 ^ m - 1)));
  Print("SPF m=", m, ": 궤도 크기 ", szs, " 예상 ", want, " 같다: ", szs = want, "\n");
  Print("SPF m=", m, ": 집합 D, A, P0, P1의 크기 ", List([setD, setA, setP0, setP1], Length), " 이고 네 집합이 H의 궤도와 하나씩 같다: ",
        Set([setD, setA, setP0, setP1]) = Set(orbs), "\n");
  # (3) 계수 1 벡터에서 f = 0
  Print("SPF m=", m, ": 계수 1 벡터(D와 A)에서 f = 0: ", ForAll(Union(setD, setA), i -> IsZero(fval(vecs[i]))), "\n");
  # (2) 증명에 쓰는 원소
  # a를 Sp(m,2) 밖의 GL(m,2) 원소로 고르고 b = B a^-T B^-1 (a B b^T = B)
  repeat
    a := PseudoRandom(GL(m, 2));
  until not (a * B * TransposedMat(a) = B);
  b := B * TransposedMat(a) ^ -1 * Binv;
  Print("SPF m=", m, ": a B b^T = B: ", a * B * TransposedMat(b) = B, "\n");
  ga := P(Kr(a, E11) + Kr(b, E22));
  Print("SPF m=", m, ": g_a가 A와 P1을 보존: ", OnSets(setA, ga) = setA and OnSets(setP1, ga) = setP1, ", H에 든다: ", ga in H, "\n");
  # r_C: D를 점별로 고정하고 f를 보존하는 원소. (x, y) -> (x + (x+y) C', y + (x+y) C'), C' = S B^-1, S는 교대행렬
  repeat
    S := NullMat(m, m, F);
    for i in [1 .. m] do for j in [i + 1 .. m] do
      if Random([0, 1]) = 1 then S[i][j] := One(F); S[j][i] := One(F); fi;
    od; od;
    Cp := S * Binv;
  until Cp <> Im and not IsZero(Cp);
  # 행 벡터 v = (x_1, y_1, ..., x_m, y_m)에 오른쪽에서 곱하는 행렬: 새 x_j = x_j + sum_i (x_i + y_i) C'[i][j], 새 y_j = y_j + sum_i (x_i + y_i) C'[i][j]
  rC := NullMat(2 * m, 2 * m, F);
  for i in [1 .. m] do for j in [1 .. m] do
    rC[2 * i - 1][2 * j - 1] := Cp[i][j];
    rC[2 * i - 1][2 * j] := Cp[i][j];
    rC[2 * i][2 * j - 1] := Cp[i][j];
    rC[2 * i][2 * j] := Cp[i][j];
  od; od;
  rC := rC + IdentityMat(2 * m, F);
  g := P(rC);
  Print("SPF m=", m, ": r_C가 f를 보존: ", ForAll([1 .. npts], i -> fval(vecs[i] * rC) = fval(vecs[i])), ", D를 점별로 고정: ", ForAll(setD, i -> i ^ g = i),
        ", D와 P1을 보존: ", OnSets(setD, g) = setD and OnSets(setP1, g) = setP1, ", H에 든다: ", g in H, "\n");
  # S_3의 3-순환: f를 보존하고 P0, P1, D (x) A = Seg를 보존, D와 A는 섞인다
  cy := P(Kr(Im, cyc));
  sw := P(Kr(Im, swp));
  Print("SPF m=", m, ": 3-순환이 f, P0, P1을 보존: ", ForAll([1 .. npts], i -> fval(vecs[i ^ cy]) = fval(vecs[i])), " ", OnSets(setP0, cy) = setP0, " ", OnSets(setP1, cy) = setP1,
        ", 3-순환은 H에 든다: ", cy in H, ", D를 A의 일부로 옮긴다: ", not (OnSets(setD, cy) = setD), "\n");
  # Seg = D 합 A가 H의 궤도 합집합이고 T = GL(X) (x) S_3에서 보존된다(생성 원소로 확인)
  T := Union(setD, setA);
  Print("SPF m=", m, ": Seg의 크기 ", Length(T), " = 3 (2^m - 1) = ", 3 * (2 ^ m - 1), ": ", Length(T) = 3 * (2 ^ m - 1), ", 3-순환과 swap과 a (x) 1이 Seg를 보존: ",
        OnSets(T, cy) = T and OnSets(T, sw) = T and OnSets(T, P(Kr(a, I2))) = T, "\n");
end;

for m in [4, 6] do
  RunOne(m);
od;
QUIT;
