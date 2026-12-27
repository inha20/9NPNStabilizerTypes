# scripts/check_linear_tensor_b8.g (Claude가 쓴 코드이고 저자 검토 전이다)
# b = 8에서 D_lin = 1이고 c_lin = 3인 닫힌 류를 부분군 격자의 번호 없이 직접 구성해서 확인한다.
# 구성: V = F_2^8 = X (x) W, X = F_2^4, W = F_2^2이고 GL(4,2)의 부분군 Y와 GL(2,2) = S_3의 부분군 A로 H = Y (x) A(크로네커 곱들이 만드는 군)를 만든다.
#   K4 = GL(4,2) (x) C_2 (정리 CE의 K_4), SP = Sp(4,2) (x) C_2, GAML = GammaL(2,4) (x) S_3, SGAML = SigmaL(2,4) (x) S_3(SigmaL(2,4) = SL(2,4).2 = S_5, GammaL(2,4)의 지수 3 부분군; 위수 720),
#   비교용 GL4 = GL(4,2) (x) 1.
#   여기서 C_2는 W의 두 좌표를 바꾸는 행렬이 만드는 군, S_3 = GL(2,2)이다.
# 각 H마다 점 255개 위의 궤도 분할, 닫힘(각 궤도를 제자리에 두는 G의 원소들의 군이 H인가), N_G(H)의 위수를 구하고,
#   궤도를 색 부류로 묶는 모든 집합 분할에 대해 G = GL(8,2) 안의 안정자군(각 부류를 제자리에 두는 원소들의 군)의 위수를 직접 센다.
#   D_lin = 1은 N_G(H) = H와 같다. c_lin은 안정자군의 위수가 |H|인 집합 분할의 최소 블록 수이다(색칠은 H의 궤도 위에서 상수여야 하고, 안정자군은 색 부류의 모양만으로 정해진다).
# 마지막에 scripts/check_linear_recount.g의 RecountOne(N/H의 작용으로 구별수와 c를 세는 다른 코드)의 값과 비교한다.
# 크기 120인 궤도(SP)는 X 위 교대형식 B로 (x, y) -> B(x, y)가 정하는 이차형식이 1인 점들의 집합과 같은지도 확인한다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g scripts/check_linear_tensor_b8.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
RB := 8;
LIBONLY := true;
if not IsBound(LIBPATH) then LIBPATH := "scripts/check_linear_recount.g"; fi;
Read(LIBPATH);

Kr := KroneckerProduct;
I2 := IdentityMat(2, F);
I4 := IdentityMat(4, F);
swp := [[0, 1], [1, 0]] * One(F);
cyc := [[0, 1], [1, 1]] * One(F);

BD := function(a, b)
  local n1, n2, m, i, j;
  n1 := Length(a); n2 := Length(b);
  m := NullMat(n1 + n2, n1 + n2, F);
  for i in [1 .. n1] do for j in [1 .. n1] do m[i][j] := a[i][j]; od; od;
  for i in [1 .. n2] do for j in [1 .. n2] do m[n1 + i][n1 + j] := b[i][j]; od; od;
  return m;
end;

# 원소 y의 목록과 A의 생성 행렬 목록에서 H = Y (x) A의 생성 행렬 목록
TensorGens := function(ygens, agens)
  return Concatenation(List(ygens, y -> Kr(y, I2)), List(agens, a -> Kr(I4, a)));
end;

cond := function(c, a, b)
  if c then return a; else return b; fi;
end;

# H의 궤도 분할과 모든 집합 분할의 안정자군 위수를 구하는 함수
Examine := function(name, hgens, extra)
  local H, parts, k, szs, hc, N, P, st, b, pts, ord, best, rr, ratio, nb;
  H := Group(List(hgens, m -> Permutation(m, vecs, OnRight)));
  if not ForAll(GeneratorsOfGroup(H), g -> g in G) then Print("오류: ", name, "의 생성원이 G에 없다\n"); fi;
  parts := SortedList(List(Orbits(H, [1 .. npts]), Set));
  k := Length(parts);
  szs := List(parts, Length);
  hc := Size(FixAll(parts)) = Size(H);
  N := Normalizer(G, H);
  Print("TENS ", name, ": |H|=", Size(H), " 궤도 수 k=", k, " 궤도크기=", szs, " 닫힘=", hc, " |N_G(H)|=", Size(N),
        " (D_lin=1 이면 |N_G(H)|=|H|: ", Size(N) = Size(H), ")\n");
  Print("TENS ", name, ": 궤도 번호와 크기 ", List([1 .. k], i -> [i, szs[i]]), "\n");
  best := fail;
  for P in PartitionsSet([1 .. k]) do
    nb := Length(P);
    if nb >= 2 then
      st := G;
      for b in P{[1 .. nb - 1]} do
        pts := Union(parts{b});
        st := Stabilizer(st, pts, OnSets);
      od;
      ord := Size(st);
      ratio := ord / Size(H);
      if nb <= 3 then
        Print("TENS ", name, ":   분할(궤도 번호) ", P, " 궤도 크기 ", List(P, b -> List(b, i -> szs[i])), " 안정자군 위수=", ord, " (|H|의 ", ratio, "배)", cond(ratio = 1, " <- 안정자군이 H", ""), "\n");
      fi;
      if ord = Size(H) and (best = fail or nb < best) then best := nb; fi;
    fi;
  od;
  Print("TENS ", name, ": 모든 집합 분할로 센 c_lin = ", best, "\n");
  rr := RecountOne(H, 1, 1, name);
  Print("TENS ", name, ": RecountOne의 (|N/H|, D, c) = (", rr[4], ", ", rr[5], ", ", rr[6], ")\n");
  if extra <> fail then extra(H, parts); fi;
  return [Size(H), k, szs, Size(N) = Size(H), best, rr[5], rr[6]];
end;

bas4 := Basis(GF(4));
fr4 := List(bas4, x -> Coefficients(bas4, x ^ 2));
yGL := GeneratorsOfGroup(GL(4, 2));
ySp := GeneratorsOfGroup(Sp(4, 2));
yGaL := Concatenation(List(GeneratorsOfGroup(GL(2, 4)), g -> BlownUpMat(bas4, g)), [BD(fr4, fr4)]);
ySiL := Concatenation(List(GeneratorsOfGroup(SL(2, 4)), g -> BlownUpMat(bas4, g)), [BD(fr4, fr4)]);
Print("TENS 부분군 Y의 위수: GL(4,2)=", Size(Group(yGL)), " Sp(4,2)=", Size(Group(ySp)), " GammaL(2,4)=", Size(Group(yGaL)), " SigmaL(2,4)=", Size(Group(ySiL)), "\n");

# SP의 크기 120인 궤도가 이차형식 값 1인 점들의 집합인지 확인한다. 좌표 (x_1, ..., x_4, y_1, ..., y_4)는 벡터 v의 2i-1번째와 2i번째 성분이다.
CheckForm := function(H, parts)
  local B, f, ones, big;
  B := InvariantBilinearForm(Sp(4, 2)).matrix;
  f := function(v)
    local x, y;
    x := List([1 .. 4], i -> v[2 * i - 1]);
    y := List([1 .. 4], i -> v[2 * i]);
    return x * B * y;
  end;
  ones := Filtered([1 .. npts], i -> f(vecs[i]) = One(F));
  big := First(parts, q -> Length(q) = 120);
  Print("TENS SP: B(x,y)=1인 점 ", Length(ones), "개, 크기 120인 궤도와 같다: ", Set(ones) = Set(big), "\n");
  Print("TENS SP: |GO^+(8,2)| = ", Size(GO(1, 8, 2)), " (이차형식 값이 1인 점집합의 안정자군은 이 군이다)\n");
end;

res := [];
Add(res, Examine("GL4", TensorGens(yGL, []), fail));
Add(res, Examine("K4", TensorGens(yGL, [swp]), fail));
Add(res, Examine("SP", TensorGens(ySp, [swp]), CheckForm));
Add(res, Examine("GAML", TensorGens(yGaL, [swp, cyc]), fail));
Add(res, Examine("SGAML", TensorGens(ySiL, [swp, cyc]), fail));
Print("TENS 끝: ", res, "\n");
QUIT;
