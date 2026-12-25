# identify_c4_classes_small_n.g
# check_value_count_small_n.py 가 "값이 4개 필요하다"고 센 B_n (n = 3, 4) 의 닫힌 류가 어떤 군인지, 손으로 읽은 대로 확인한다.
#   n = 3: <(1,1,1) 평행이동>
#   n = 4: 평행이동군 <e_4, e_1+e_2+e_3>(위수 4)와 K_4 x <(1,1,1,1) 평행이동>(위수 8). K_4 = <(1 2)(3 4), (1 3)(2 4)> 는 변수의 순열이다.
#   비교로 K_4 자신(값 3개가 필요한 류, 노트 2.6절)도 적는다.
# 각 군에 대해 B_n 안의 켤레류 번호(export_bn_small_classes.g 의 번호와 같은 ConjugacyClassesSubgroups 순서), 위수, 꼭짓점 궤도, 평행이동 부분 T 의 위수,
# 유형의 모양 (m = n - log2|T|, 궤도 수 k, K-궤도 크기 = H-궤도 크기 / |T|)을 적는다. 유형 쪽 c = 4 목록(analyze_local_cover_output.txt 의 C4 줄)과 견주는 용도이다.
# 사용: gap -q -A -o 3g scripts/identify_c4_classes_small_n.g < /dev/null
# 2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다.
SizeScreen([250, 24]);;
MakeBn := function(n)
  local N, FlipPerm, SwapPerm, G;
  N := 2^n;
  FlipPerm := function(i)
    return PermList(List([0..N-1], v -> 1 + (v + 2^(i-1) * (1 - 2*(QuoInt(v, 2^(i-1)) mod 2)) )));
  end;
  SwapPerm := function(i, j)
    local img, v, bi, bj, w;
    img := [];
    for v in [0..N-1] do
      bi := QuoInt(v, 2^(i-1)) mod 2;
      bj := QuoInt(v, 2^(j-1)) mod 2;
      w := v - bi*2^(i-1) - bj*2^(j-1) + bj*2^(i-1) + bi*2^(j-1);
      Add(img, w+1);
    od;
    return PermList(img);
  end;
  G := Group(Concatenation(List([1..n], FlipPerm), List([1..n-1], i -> SwapPerm(i, i+1))));
  return rec(G := G, flip := FlipPerm, N := N, n := n);
end;;
CoordPerm := function(B, pi)   # 변수(좌표)의 순열 pi (길이 n 의 목록)를 꼭짓점의 치환으로
  return PermList(List([0..B.N-1], v -> 1 + Sum([1..B.n], i -> (QuoInt(v, 2^(i-1)) mod 2) * 2^(pi[i]-1))));
end;;
# v xor t (정수 비트 연산)
NumberGxor := function(a, b)
  local r, p;
  r := 0; p := 1;
  while a > 0 or b > 0 do
    if (a mod 2) <> (b mod 2) then r := r + p; fi;
    a := QuoInt(a, 2); b := QuoInt(b, 2); p := p * 2;
  od;
  return r;
end;;
Describe := function(B, name, H)
  local classes, ci, orbs, T, nT, m;
  classes := ConjugacyClassesSubgroups(B.G);
  ci := PositionProperty(classes, c -> Size(Representative(c)) = Size(H) and IsConjugate(B.G, Representative(c), H));
  orbs := Orbits(Representative(classes[ci]), [1..B.N]);
  # 평행이동 부분 T: 꼭짓점 0 의 상 t 에 대해 v -> v xor t 와 같은 H 의 원소 (점 번호 = 꼭짓점 + 1)
  T := Filtered(Elements(H), g -> ForAll([0..B.N-1], v ->
         (((v+1)^g) - 1) = NumberGxor(v, ((1^g) - 1)) ) );
  nT := Length(T);
  m := B.n - LogInt(nT, 2);
  Print("n=", B.n, " ", name, ": 류 번호 ", ci, ", |H|=", Size(H), ", |T|=", nT, ", m=", m, ", 꼭짓점 궤도 ", Length(orbs),
        "개, 궤도 크기/|T| ", SortedList(List(orbs, Length) / nT), ", 궤도 ", List(orbs, o -> List(o, x -> x - 1)), "\n");
end;;
B3 := MakeBn(3);;
Describe(B3, "<(1,1,1) 평행이동>", Group(Product(List([1..3], B3.flip))));
B4 := MakeBn(4);;
Describe(B4, "<e_4, e_1+e_2+e_3 평행이동>", Group(B4.flip(4), B4.flip(1)*B4.flip(2)*B4.flip(3)));
K4perms := [CoordPerm(B4, [2,1,4,3]), CoordPerm(B4, [3,4,1,2])];;
Describe(B4, "K_4 x <(1,1,1,1) 평행이동>", Group(Concatenation(K4perms, [Product(List([1..4], B4.flip))])));
Describe(B4, "K_4 (비교: 값 3개가 필요)", Group(K4perms));
QUIT;
