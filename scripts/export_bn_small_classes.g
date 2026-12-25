# export_bn_small_classes.g
# B_n (n = 3, 4) 의 부분군 켤레류마다 위수, 닫힘 여부, 꼭짓점 궤도를 내보내고 B_n 의 원소 전체를 점의 치환으로 내보낸다.
# check_value_count_small_n.py 가 이 출력을 읽어 닫힌 류마다 "함수가 값을 몇 개까지 가져야 이 군이 안정화군으로 나타나는가"를 전수로 센다.
#
# 사용:  gap -q -A -o 3g -c "NN := 4;" scripts/export_bn_small_classes.g < /dev/null > 출력파일
#        (NN 을 안 주면 4. n = 4 는 1분 안쪽이다.)
# 출력 줄: "H 류번호 위수 닫힘 궤도수 [[궤도], ...]" (꼭짓점 v = (x_1, ..., x_n) 는 번호 sum x_i 2^(i-1), 0 부터),
#          "E [ 점 0..N-1 의 상 ]" (B_n 의 원소 하나; 점의 상도 0 부터).
# 2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다.
if not IsBound(NN) then NN := 4; fi;
n := NN;;
N := 2^n;;
FlipPerm := function(i)
  return PermList(List([0..N-1], v -> 1 + (v + 2^(i-1) * (1 - 2*(QuoInt(v, 2^(i-1)) mod 2)) )));
end;;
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
end;;
G := Group(Concatenation(List([1..n], FlipPerm), List([1..n-1], i -> SwapPerm(i, i+1))));;
Print("# n = ", n, ", |B_n| = ", Size(G), "\n");
elms := Elements(G);;
classes := ConjugacyClassesSubgroups(G);;
Print("# classes ", Length(classes), "\n");
for ci in [1..Length(classes)] do
  H := Representative(classes[ci]);
  orbs := Orbits(H, [1..N]);
  cnt := 0;
  for g in elms do
    if ForAll(orbs, o -> ForAll(o, p -> p^g in o)) then cnt := cnt + 1; fi;
  od;
  Print("H ", ci, " ", Size(H), " ", cnt = Size(H), " ", Length(orbs), " ", List(orbs, o -> List(o, x -> x - 1)), "\n");
od;
Print("# elements\n");
for g in elms do
  Print("E ", ListPerm(g, N) - 1, "\n");
od;
QUIT;
