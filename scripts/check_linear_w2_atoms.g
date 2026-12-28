# scripts/check_linear_w2_atoms.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 텐서 꼴 H = Y (x) GL(W) <= GL(X (x) W)(X = F_2^YM, W = F_2^ZN, YM != ZN)의 닫힌 위군(= 색칠의 안정자군)의 병합 구조를 G = GL(YM*ZN, 2) 안에서 직접 센다.
# 목적: 노트 3절 (23)의 (14)의 예외 류(c > max(D_lin, 2))가 왜 생기는지 본다. H의 궤도가 k개일 때 H를 진부분군으로 갖는 닫힌 군 S는
#   G의 안정자군으로 얻어지고(S의 궤도 분할은 H-궤도 분할의 합침), 2색 색칠이 모두 H보다 큰 안정자군을 가지면(= 모두 어떤 위군 S의 궤도 분할과 맞으면) c >= 3이다.
# 하는 일(류 하나에 대해):
#   (1) H-궤도마다 크기, 텐서 계수(1이면 Seg), 짝 궤도(Y의 궤도 크기)를 적는다.
#   (2) 2색 색칠(궤도 집합의 둘로 가름) 2^(k-1) - 1개마다 G 안 안정자군 S의 위수 |S|/|H|, S가 T = GL(X) (x) GL(W) 안에 드는지, N_G(H)를 정규화하는지,
#       S의 궤도가 H-궤도를 어떻게 합치는지를 적는다.
#   (3) 쌍 병합 S_ab(궤도 a, b를 한 덩어리로 묶고 나머지는 제자리에 두는 G의 원소들의 군)의 |S_ab|/|H|를 적고, |S_ab| > |H|인 쌍을 변으로 하는 병합 그래프가
#       이분 그래프인지 본다. 이분이 아니면(홀수 사이클) 모든 2색 색칠이 어떤 쌍 병합군에 맞으므로 c >= 3이다.
#   (4) 옵션 TRIPLES := true이면 세 궤도 병합도 센다(쌍 병합만으로 덮이지 않을 때).
# 옵션: YM(기본 4), ZN(기본 2), YORD와 YSIZES(Y의 대표 위수와 H-궤도 크기의 정렬 목록으로 류를 고른다; scripts/search_linear_b6.g의 YZ 방식과 같다; YORD := 0이면 닫힌 류 전부), TRIPLES(기본 false), COL2(기본 true), KLIM(기본 12), LIBPATH.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 6g -c "YM := 4; ZN := 2; YORD := 120; YSIZES := [30,45,60,120];" scripts/check_linear_w2_atoms.g < /dev/null
# (4, 2)의 예외 다섯 류: (YORD, YSIZES) = (60, [30,45,180]) [Gamma L(2,4) x S3], (120, [30,45,60,120]) [Sigma L(2,4) x S3], (48, [6,9,36,36,72,96]), (12, [6,9,24,36,36,72,72]), (24, [6,9,36,36,36,36,48,48]).
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(YM) then YM := 4; fi;
if not IsBound(ZN) then ZN := 2; fi;
if not IsBound(TRIPLES) then TRIPLES := false; fi;
if not IsBound(COL2) then COL2 := true; fi;      # false이면 2색 색칠의 안정자군을 세지 않는다(쌍 병합만)
if not IsBound(KLIM) then KLIM := 12; fi;        # 모든 류 모드에서 궤도가 이보다 많은 류는 건너뛴다
if not IsBound(YORD) then YORD := 0; fi;         # 0이면 모든 닫힌 류(궤도 분할이 다른 것만)를 센다
if not IsBound(YSIZES) then YSIZES := []; fi;
if not IsBound(LIBPATH) then LIBPATH := "scripts/check_linear_recount.g"; fi;
RB := YM * ZN;
LIBONLY := true;
Read(LIBPATH);
Kr := KroneckerProduct;
IY := IdentityMat(YM, F); IZ := IdentityMat(ZN, F);
zg := GeneratorsOfGroup(GL(ZN, 2));
TT := Group(Concatenation(List(GeneratorsOfGroup(GL(YM, 2)), a -> Permutation(Kr(a, IZ), vecs, OnRight)), List(zg, z -> Permutation(Kr(IY, z), vecs, OnRight))));
Print("W2A: b = ", RB, ", |T| = ", Size(TT), ", 점 ", npts, "개\n");

# 점 p의 텐서 계수(벡터를 YM x ZN 행렬로 읽는다; 1이면 Seg)
RankPt := function(p)
  local v;
  v := vecs[p];
  return RankMat(List([1 .. YM], i -> List([1 .. ZN], j -> v[(i - 1) * ZN + j])));
end;

# 점 집합들(색 부류)을 하나씩 제자리에 두는 G의 원소들의 군. 가장 큰 부류는 나머지의 합의 보수라 생략하고, 반 넘는 집합은 보수로 바꾼다.
GStab := function(blocks)
  local bl, sets, s, st, pts;
  bl := ShallowCopy(blocks);
  SortBy(bl, Length);
  if Length(bl) > 1 then Remove(bl); fi;
  sets := [];
  for pts in bl do
    if Length(pts) = 0 or Length(pts) = npts then continue; fi;
    if 2 * Length(pts) > npts then pts := Difference([1 .. npts], pts); fi;
    Add(sets, Set(pts));
  od;
  SortBy(sets, Length);
  st := G;
  for s in sets do st := Stabilizer(st, s, OnSets); od;
  return st;
end;

# H-궤도 부분집합 idx들을 한 덩어리로 묶고 나머지는 하나씩 둔 부류들
BlocksMerge := function(parts, merged)
  local bl, i;
  bl := [Union(parts{merged})];
  for i in [1 .. Length(parts)] do
    if not i in merged then Add(bl, parts[i]); fi;
  od;
  return bl;
end;

# 순열군 S가 궤도 분할에서 H-궤도를 어떻게 합치는지: H-궤도 번호들의 부분집합들의 집합
MergePattern := function(S, parts, orbOf)
  local res, o;
  res := [];
  for o in Orbits(S, [1 .. npts]) do
    Add(res, Set(List(o, p -> orbOf[p])));
  od;
  return Set(res);
end;

H := fail; u := 0;   # 아래 함수들이 참조하는 전역 변수(경고를 없애려고 미리 정한다)

# 류 고르기
cls := ConjugacyClassesSubgroups(GL(YM, 2));
Print("W2A: GL(", YM, ",2)의 부분군 류 ", Length(cls), "개\n");
sel := [];
if YORD = 0 then
  sel := [1 .. Length(cls)];
else
  for i in [1 .. Length(cls)] do
    Yr := Representative(cls[i]);
    if Size(Yr) <> YORD then continue; fi;
    H0 := Group(Concatenation(List(GeneratorsOfGroup(Yr), a -> Permutation(Kr(a, IZ), vecs, OnRight)), List(zg, z -> Permutation(Kr(IY, z), vecs, OnRight))));
    if SortedList(List(Orbits(H0, [1 .. npts]), Length)) = YSIZES then Add(sel, i); fi;
  od;
fi;
Print("W2A: 고른 류 ", Length(sel), "개 ", sel, "\n");
seenKeys := [];

for ci in sel do
  Yr := Representative(cls[ci]);
  H0 := Group(Concatenation(List(GeneratorsOfGroup(Yr), a -> Permutation(Kr(a, IZ), vecs, OnRight)), List(zg, z -> Permutation(Kr(IY, z), vecs, OnRight))));
  parts := List(Orbits(H0, [1 .. npts]), Set);
  SortBy(parts, p -> [Length(p), p[1]]);
  H := TT;
  for c in parts do
    if Size(H) > 1 and Length(c) < npts then H := Stabilizer(H, c, OnSets); fi;
  od;
  hs := Size(H);
  k := Length(parts);
  key := [hs, SortedList(List(parts, Length))];
  if key in seenKeys then continue; fi;     # 같은 닫힘(같은 궤도 분할)은 한 번만
  AddSet(seenKeys, key);
  if k > KLIM then Print("W2A 건너뜀 Y#", ci, " |H|=", hs, " k=", k, " > KLIM\n"); continue; fi;
  orbOf := [];
  for i in [1 .. k] do for p in parts[i] do orbOf[p] := i; od; od;
  Print("W2A 류 Y#", ci, " |Y|=", YORD, " |H|=", hs, " k=", k, "\n");
  rk := List(parts, o -> RankPt(o[1]));
  for i in [1 .. k] do
    if rk[i] = 1 then yo := Length(parts[i]) / (2^ZN - 1);       # Seg: GL(W)가 W의 0 아닌 벡터에 이행
    elif rk[i] = ZN then yo := Length(parts[i]) / Size(GL(ZN, 2)); # 계수가 ZN이면 GL(W)가 정칙으로 일으킨다
    else yo := "-"; fi;
    Print("W2A 궤도 ", i, " 크기=", Length(parts[i]), " 텐서계수=", rk[i], " Y-궤도 크기=", yo, "\n");
  od;
  # N_G(H)를 정규화하는지 시험: S의 생성원이 H의 생성원을 H 안에 두는가
  Normalizes := function(S)
    return ForAll(GeneratorsOfGroup(S), s -> ForAll(GeneratorsOfGroup(H), h -> h^s in H));
  end;
  InT := function(S) return ForAll(GeneratorsOfGroup(S), s -> s in TT); end;
  # (2) 2색 색칠
  ncov := 0; nunc := 0; t0 := Runtime();
  if COL2 then maxmask := 2^(k - 1) - 1; else maxmask := 0; fi;
  for mask in [1 .. maxmask] do
    A := Filtered([2 .. k], i -> (QuoInt(mask, 2^(i - 2)) mod 2) = 1);
    S := GStab([Union(parts{A}), Union(parts{Difference([1 .. k], A)})]);
    ss := Size(S) / hs;
    pat := MergePattern(S, parts, orbOf);
    pat := Filtered(pat, x -> Length(x) > 1);
    Print("W2A 2색 A=", A, " |S|/|H|=", ss, " T안=", InT(S), " N정규화=", Normalizes(S), " 합침=", pat, "\n");
    if ss = 1 then nunc := nunc + 1; else ncov := ncov + 1; fi;
  od;
  if COL2 then Print("W2A 2색 색칠 ", 2^(k - 1) - 1, "개 가운데 안정자군이 H인 것 ", nunc, "개, 더 큰 것 ", ncov, "개 (", Runtime() - t0, " ms)\n"); fi;
  # (3) 쌍 병합
  edges := []; nT := 0; nN := 0; nO := 0; t0 := Runtime();
  for a in [1 .. k - 1] do for b in [a + 1 .. k] do
    S := GStab(BlocksMerge(parts, [a, b]));
    ss := Size(S) / hs;
    pat := Filtered(MergePattern(S, parts, orbOf), x -> Length(x) > 1);
    Print("W2A 쌍 병합 (", a, ",", b, ") |S|/|H|=", ss, " T안=", InT(S), " N정규화=", Normalizes(S), " 합침=", pat, "\n");
    if ss > 1 then
      Add(edges, [a, b]);
      if Normalizes(S) then nN := nN + 1; elif InT(S) then nT := nT + 1; else nO := nO + 1; fi;
    fi;
  od; od;
  Print("W2A 병합 그래프의 변 ", Length(edges), "개: ", edges, " (", Runtime() - t0, " ms)\n");
  # 이분 그래프 시험(변이 있는 연결 성분마다 2색 칠하기)
  col := List([1 .. k], i -> 0); bip := true;
  for s0 in [1 .. k] do
    if col[s0] <> 0 then continue; fi;
    col[s0] := 1; queue := [s0];
    while Length(queue) > 0 do
      u := Remove(queue, 1);
      for e in edges do
        if u in e then
          v := First(e, x -> x <> u);
          if col[v] = 0 then col[v] := 3 - col[u]; Add(queue, v);
          elif col[v] = col[u] then bip := false; fi;
        fi;
      od;
    od;
  od;
  Print("W2A 병합 그래프 이분 그래프인가: ", bip, "\n");
  Print("W2A 요약 Y#", ci, " |Y|=", Size(Yr), " |H|=", hs, " k=", k, " 궤도크기=", SortedList(List(parts, Length)), " 변 ", Length(edges), "개(N 정규화 ", nN, ", T 안이고 비정규화 ", nT, ", T 밖 ", nO, ") 이분=", bip, "\n");
  if TRIPLES then
    t0 := Runtime();
    for tr in Combinations([1 .. k], 3) do
      S := GStab(BlocksMerge(parts, tr));
      ss := Size(S) / hs;
      pat := Filtered(MergePattern(S, parts, orbOf), x -> Length(x) > 1);
      Print("W2A 셋 병합 ", tr, " |S|/|H|=", ss, " T안=", InT(S), " N정규화=", Normalizes(S), " 합침=", pat, "\n");
    od;
    Print("W2A 셋 병합 끝 (", Runtime() - t0, " ms)\n");
  fi;
od;
Print("W2A 끝\n");
