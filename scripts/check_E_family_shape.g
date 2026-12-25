# check_E_family_shape.g
# ======================
# 노트 3절 "일반 n (5)"의 명제 F(E_m 위의 무한 족)를 P 안에서 직접 시험한다.
#
# 설정. V = F_2^m = F_2 x W, W = F_2^r (r = m-1), w = (1,0).  A = E_m = { (s,y) -> (s + lam(y), y) : lam in W^* }.
#   P = V x| E_m = { (lam, b0, b') : (s,y) -> (s + lam(y) + b0, y + b') },  |P| = 2^(2m-1).
#   K = { (lam, beta0(lam), beta'(lam)) : lam in Phi },  Phi = <e_1^*, ..., e_{r-1}^*>,
#     beta'(e_j^*) = (B 의 j 번째 열, t_j),  B: (r-1)x(r-1) 대칭 영대각 행렬, t in F_2^(r-1), rank [B;t] = r-1,
#     beta0(sum x_i e_i^*) = sum_{i<j} B_ij x_i x_j.
# 점 번호는 1 + s + 2*y (y 는 0..2^r-1 의 비트 벡터).
#
# 이 스크립트가 하는 일.
#  [1] m = 2..9: 위 K 하나를 만들어 |P|, |K|, K-궤도의 길이(2^(m-2) 가 넷), 닫힘(Stab_P(g_K) = K),
#      |N_P(K)| = 2^(m+1), N_P(K)/K 가 K-궤도 넷 위에 하는 작용의 위수(8), 그리고 K-불변 색칠 16개 가운데
#      Stab_P(g) 가 K 보다 큰 것의 수(16 이어야 안 나타남)를 센다.
#  [2] (B,t) 의 수 a_m 과 예측 (2^(m-1)-1) a_m (= V 와 만나지 않고 V 위에 자유롭게 작용하는 위수 2^(m-2) 인 K 의 P-켤레류 수,
#      Phi 의 수 2^(m-1)-1 에 a_m 을 곱한 것).  m <= 4 는 P 의 부분군 켤레류를 ConjugacyClassesSubgroups 로 모두 구해 직접 센 값과 견준다.
#
# 실행: gap -q -A scripts/check_E_family_shape.g < /dev/null     (GAP 4.16.1 에서 약 10초)
#
# 2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.

SizeScreen([400, 24]);

par := function(x) local c; c := 0; while x > 0 do c := c + (x mod 2); x := QuoInt(x,2); od; return c mod 2; end;
bitand := function(a,b) local r, p; r := 0; p := 1; while a > 0 and b > 0 do if a mod 2 = 1 and b mod 2 = 1 then r := r + p; fi; a := QuoInt(a,2); b := QuoInt(b,2); p := p*2; od; return r; end;
bitxor := function(a,b) local r, p; r := 0; p := 1; while a > 0 or b > 0 do if (a mod 2) <> (b mod 2) then r := r + p; fi; a := QuoInt(a,2); b := QuoInt(b,2); p := p*2; od; return r; end;

# (lam, b0, bp) 가 V 위에 하는 순열. lam, bp 는 r 비트 마스크.
ElPerm := function(r, lam, b0, bp)
  local img, s, y, ns, ny;
  img := [];
  for y in [0..2^r-1] do for s in [0,1] do
    ns := (s + par(bitand(lam,y)) + b0) mod 2; ny := bitxor(y, bp);
    img[1+s+2*y] := 1 + ns + 2*ny;
  od; od;
  return PermList(img);
end;

# P 의 생성원: (e_i^*,0,0), (0,1,0), (0,0,e_j)
GensP := function(r)
  local gens, i;
  gens := [];
  for i in [1..r] do Add(gens, ElPerm(r, 2^(i-1), 0, 0)); od;
  Add(gens, ElPerm(r, 0, 1, 0));
  for i in [1..r] do Add(gens, ElPerm(r, 0, 0, 2^(i-1))); od;
  return gens;
end;

# 대칭 영대각 j x j 행렬 B 와 t in F_2^j 의 모든 쌍 가운데 rank [B;t] = j 인 것을 차례로 훑는다 (j = r-1).
ForEachBT := function(j, f)
  local pairs, mask, p, B, c, t, rows;
  pairs := Filtered(Cartesian([1..j],[1..j]), x -> x[1] < x[2]);
  for mask in [0..2^Length(pairs)-1] do
    B := NullMat(j, j);
    for p in [1..Length(pairs)] do
      if (QuoInt(mask, 2^(p-1)) mod 2) = 1 then B[pairs[p][1]][pairs[p][2]] := 1; B[pairs[p][2]][pairs[p][1]] := 1; fi;
    od;
    for c in [0..2^j-1] do
      t := List([1..j], i -> QuoInt(c, 2^(i-1)) mod 2);
      rows := List([1..j], i -> B[i]); Add(rows, t);
      if RankMat(rows * Z(2)^0) = j then if f(B, t) = true then return; fi; fi;
    od;
  od;
end;

CountBT := function(j)
  local cnt;
  if j = 0 then return 1; fi;
  cnt := 0;
  ForEachBT(j, function(B, t) cnt := cnt + 1; return false; end);
  return cnt;
end;

# 첫 번째 (B,t) 에서 K 의 생성원
MakeK := function(r)
  local j, B, t, gensK, i, e, bm;
  j := r - 1;
  if j = 0 then return []; fi;
  ForEachBT(j, function(B1, t1) B := B1; t := t1; return true; end);
  gensK := [];
  for i in [1..j] do
    bm := 0; for e in [1..j] do if B[e][i] = 1 then bm := bm + 2^(e-1); fi; od;
    if t[i] = 1 then bm := bm + 2^j; fi;
    Add(gensK, ElPerm(r, 2^(i-1), 0, bm));     # beta0(e_i^*) = 0
  od;
  return gensK;
end;

CheckShape := function(m)
  local r, P, K, orbs, sizes, closed, J, S, nBig, N, act, nCol;
  r := m - 1;
  P := Group(GensP(r));
  K := Group(Concatenation(MakeK(r), [()]));
  orbs := List(Orbits(K, [1..2^m]), Set);
  sizes := List(orbs, Length);
  closed := Size(Stabilizer(P, orbs, OnTuplesSets)) = Size(K);
  nBig := 0; nCol := 0;
  for J in Combinations([1..Length(orbs)]) do
    S := Stabilizer(P, Union(orbs{J}), OnSets);
    nCol := nCol + 1;
    if Size(S) > Size(K) then nBig := nBig + 1; fi;
  od;
  N := Normalizer(P, K);
  act := ActionHomomorphism(N, orbs, OnSets);
  Print("m=", m, ": |P|=", Size(P), " (2^", 2*r+1, "), |K|=", Size(K), " (2^", m-2, "), K 의 궤도 ", sizes,
        ", 닫힘 ", closed, ", |N_P(K)|=", Size(N), " (2^", m+1, "), N_P(K)/K 의 궤도 위 작용의 위수 ", Size(Image(act)),
        ", K-불변 색칠 ", nCol, "개 가운데 Stab_P(g) 가 K 보다 큰 것 ", nBig, "개\n");
end;

# P 의 부분군 가운데 V 와 만나지 않고 V 위에 자유롭게 작용하는 위수 2^(m-2) 인 것의 P-켤레류의 수
CountFreeClasses := function(m)
  local r, P, V, cc, cnt, K;
  r := m - 1;
  P := Group(GensP(r));
  V := Group(Concatenation([ElPerm(r, 0, 1, 0)], List([1..r], i -> ElPerm(r, 0, 0, 2^(i-1)))));
  cnt := 0;
  for cc in ConjugacyClassesSubgroups(P) do
    K := Representative(cc);
    if Size(K) = 2^(m-2) and Size(Intersection(K, V)) = 1 and ForAll(Orbits(K, [1..2^m]), o -> Length(o) = Size(K)) then cnt := cnt + 1; fi;
  od;
  return cnt;
end;

Print("# [1] 위 꼴의 K 하나에 대한 직접 확인 (m = 2..9)\n");
for m in [2..9] do CheckShape(m); od;
Print("# [2] (B,t) 의 수 a_m, 예측 (2^(m-1)-1) a_m, 그리고 m <= 4 에서 부분군 켤레류를 모두 구해 센 값\n");
for m in [2..7] do
  Print("m=", m, ": a_m = ", CountBT(m-2), ", 예측 ", (2^(m-1)-1)*CountBT(m-2));
  if m <= 4 then Print(", P 의 부분군 켤레류로 직접 센 값 ", CountFreeClasses(m)); fi;
  Print("\n");
od;
QUIT;
