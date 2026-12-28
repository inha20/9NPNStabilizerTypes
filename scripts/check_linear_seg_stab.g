# scripts/check_linear_seg_stab.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 계수 1 텐서의 집합 Seg(= {x (x) y})의 GL(m*w, 2) 안 안정자 위수를 직접 세어 |T| = |GL(m,2)| |GL(w,2)|와 견준다.
# 노트 3절 (23)의 (13), (14)의 보조정리 TS(w = 2), TS'(m > w >= 2), TS''(2 <= m < w)는 m != w이면 Stab_G(Seg) = T라고 하고,
# m = w이면 인자를 맞바꾸는 x (x) y -> y (x) x가 Seg를 지키고 T에 들지 않으므로 위수가 두 배가 되어야 한다.
# 벡터 v in F_2^(m*w)를 m x w 행렬 (v[(i-1)*w + j])_{i,j}로 읽고 계수가 1인 행렬이 Seg이다.
# 옵션: PAIRS(쌍 (m, w)의 목록, 기본 [[2,2],[2,3],[3,2],[2,4],[4,2],[3,3],[2,5],[5,2],[2,6],[6,2],[3,4]]).
# 사용법: gap -q -o 4g scripts/check_linear_seg_stab.g < /dev/null (몇 초)
SizeScreen([100000, 24]);
if not IsBound(PAIRS) then PAIRS := [[2, 2], [2, 3], [3, 2], [2, 4], [4, 2], [3, 3], [2, 5], [5, 2], [2, 6], [6, 2], [3, 4]]; fi;
checkPair := function(pr)
  local m, w, b, F, vecs, seg, G, S, tsize;
  m := pr[1]; w := pr[2]; b := m * w;
  F := GF(2);
  vecs := Filtered(Elements(F^b), v -> not IsZero(v));
  seg := Filtered([1 .. Length(vecs)], p -> RankMat(List([1 .. m], i -> List([1 .. w], j -> vecs[p][(i - 1) * w + j]))) = 1);
  G := Action(GL(b, 2), vecs, OnRight);
  S := Stabilizer(G, seg, OnSets);
  tsize := Size(GL(m, 2)) * Size(GL(w, 2));
  Print("SEG (m, w) = (", m, ", ", w, ") b = ", b, " |Seg| = ", Length(seg), " |Stab_G(Seg)| = ", Size(S), " |T| = ", tsize,
        " 비 = ", Size(S) / tsize, "\n");
end;
for pr in PAIRS do checkPair(pr); od;
Print("SEG 끝\n");
