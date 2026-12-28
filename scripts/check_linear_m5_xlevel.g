# scripts/check_linear_m5_xlevel.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(MD,2)의 부분군 켤레류 목록(scripts/enum_gl_subgroup_classes.g의 출력)에서 닫힌 류 Y를 가려 세고, 닫힌 류마다 X 수준의 값을 센다(노트 3절 (23)의 (15)).
#   닫힘: Y가 X = F_2^MD의 부분공간(차원 1..d) 위의 Y-궤도를 하나씩 제자리에 두는 GL(MD,2)의 원소 전체와 같다(H = Y (x) GL(W)가 G에서 닫힐 조건; 보조정리 OW, d = min(MD, w)).
#   CLOSEDDIMS(기본 true): 모든 류에서 d = 1..MD의 닫힘을 가려 줄 "CC"와 합계를 적는다.
#   EVAL(기본 true): 차원 1..MCAP에서 닫힌 류마다 k(궤도 수), |N/Y|(N = Y의 정규화군; 닫힌 Y에서 궤도 분할의 안정자군과 같다), D_T(= N/Y가 k개 궤도에 일으키는 군의 구별수),
#     c_X(= Y-궤도의 색칠 가운데 부분공간 위의 안정자군이 Y인 것(X-좋음)이 있는 최소 색 수; D_T <= c_X <= c_lin)를 적는다("X5" 줄).
#   D_T는 k <= EXH이면 2색 색칠을 전수해 정확하고 아니면 무작위 색칠(NTRY번)의 상한이다. c_X는 D_T에서 색 수를 올려 가며 무작위로 찾는 상한이다. 줄 끝의 표식이 상한임을 알린다.
# 옵션: MD(기본 5), MCAP(기본 4), CLASSFILE(기본 "gl_subgroup_classes.g"), NTRY(3000), EXH(14), CLOSEDDIMS, EVAL, ONLY(류 번호 목록; 비면 모두).
# 점검: MD = 4(classes_m4)에서 닫힌 류 81개, D_T 분포 1, 2, 3이 24, 53, 4개이고 MD = 5에서 닫힌 류는 d = 1에서 211개, d = 2, ..., 5에서 792개이다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 6g -c "MD := 5; MCAP := 3;" scripts/check_linear_m5_xlevel.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(MD) then MD := 5; fi;
if not IsBound(MCAP) then MCAP := 4; fi;
if not IsBound(CLASSFILE) then CLASSFILE := "gl_subgroup_classes.g"; fi;
if not IsBound(NTRY) then NTRY := 3000; fi;
if not IsBound(EXH) then EXH := 14; fi;
if not IsBound(CLOSEDDIMS) then CLOSEDDIMS := true; fi;
if not IsBound(EVAL) then EVAL := true; fi;
if not IsBound(ONLY) then ONLY := []; fi;
Reset(GlobalMersenneTwister, 20261228);
Read(CLASSFILE);
F := GF(2);
vecs := NormedRowVectors(F^MD);
G5 := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
subsOf := function(d)
  return Set(List(Subspaces(F^MD, d), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v)))));
end;
subs := Concatenation(List([1 .. MD], subsOf));
sdim := Concatenation(List([1 .. MD], d -> List(subsOf(d), s -> d)));
nsubs := Length(subs);
hom := ActionHomomorphism(G5, subs, OnSets);
Psub := Image(hom);
GenY := function(ci)
  if Length(GLCLASSES[ci]) = 0 then return Group(()); fi;
  return Group(List(GLCLASSES[ci], l -> PermList(l)));
end;
idxs := [1 .. Length(GLCLASSES)];
if Length(ONLY) > 0 then idxs := ONLY; fi;
Print("X5 b=", MD, " 부분공간 ", nsubs, "개(차원 1..", MD, "), |GL|=", Size(Psub), ", 류 ", Length(GLCLASSES), "개\n");

# (A) 닫힘: 차원 1..d의 부분공간 위 Y-궤도를 하나씩 제자리에 두는 군이 Y인가
if CLOSEDDIMS then
  cnt := List([1 .. MD], d -> 0);
  for ci in idxs do
    Y := GenY(ci);
    Ys := Image(hom, Y);
    orbs := List(Orbits(Ys, [1 .. nsubs]), Set);
    flags := [];
    for d in [1 .. MD] do
      cl := Psub;
      for o in orbs do
        if sdim[o[1]] <= d and Size(cl) > Size(Ys) and Length(o) < nsubs then cl := Stabilizer(cl, o, OnSets); fi;
      od;
      if Size(cl) = Size(Ys) then Add(flags, 1); cnt[d] := cnt[d] + 1; else Add(flags, 0); fi;
    od;
    Print("CC ", ci, " |Y|=", Size(Y), " k=", Length(orbs), " 닫힘(차원 1..d, d=1..", MD, ")=", flags, "\n");
  od;
  Print("CC 합계 닫힌 류의 수(차원 1..d, d=1..", MD, "): ", cnt, "\n");
fi;

# 색칠 col(점 [1..npts]의 색 1..d)의 A 안 안정자군: 색 부류마다 집합 안정자군을 이어서 구한다
StabColour := function(A, npts, col, d)
  local st, c, S;
  st := A;
  for c in [1 .. d - 1] do
    S := Filtered([1 .. npts], i -> col[i] = c);
    if Length(S) = 0 or Length(S) = npts then continue; fi;
    if 2 * Length(S) > npts then S := Difference([1 .. npts], S); fi;
    st := Stabilizer(st, S, OnSets);
    if Size(st) = 1 then return st; fi;
  od;
  return st;
end;

# 구별수: k <= EXH이면 2색까지 정확, 아니면 무작위 상한. 반환 [D, 정확한가]
DistNum := function(A, k)
  local d, t, col, tr, ex;
  if Size(A) = 1 then return [1, true]; fi;
  if k <= EXH then
    for t in Tuples([1, 2], k) do if Size(StabColour(A, k, t, 2)) = 1 then return [2, true]; fi; od;
    ex := true;
  else
    for tr in [1 .. NTRY] do
      col := List([1 .. k], x -> Random([1, 2]));
      if Size(StabColour(A, k, col, 2)) = 1 then return [2, true]; fi;
    od;
    ex := false;
  fi;
  for d in [3 .. k] do
    for tr in [1 .. NTRY] do
      col := List([1 .. k], x -> Random([1 .. d]));
      if Size(StabColour(A, k, col, d)) = 1 then return [d, ex and d = 3]; fi;
    od;
  od;
  return [k, false];
end;

# (B) X 수준의 값: 차원 1..MCAP의 부분공간만 쓴다
if EVAL then
  subsC := Filtered([1 .. nsubs], i -> sdim[i] <= MCAP);
  nC := Length(subsC);
  homC := ActionHomomorphism(G5, subs{subsC}, OnSets);
  PsubC := Image(homC);
  StabInPsub := function(orbs, col, d)
    local sets, c, pts, st, s;
    sets := [];
    for c in [1 .. d - 1] do
      pts := Union(orbs{Filtered([1 .. Length(col)], i -> col[i] = c)});
      if Length(pts) > 0 and Length(pts) < nC then
        if 2 * Length(pts) > nC then pts := Difference([1 .. nC], pts); fi;
        Add(sets, Set(pts));
      fi;
    od;
    SortBy(sets, Length);
    st := PsubC;
    for s in sets do st := Stabilizer(st, s, OnSets); if Size(st) = 1 then return st; fi; od;
    return st;
  end;
  res := []; nclosed := 0;
  for ci in idxs do
    t0 := Runtime();
    Y := GenY(ci);
    Ys := Image(homC, Y);
    orbs := List(Orbits(Ys, [1 .. nC]), Set);
    SortBy(orbs, o -> [Length(o), o[1]]);
    k := Length(orbs);
    cl := PsubC;
    for o in orbs do
      if Size(cl) > Size(Ys) and Length(o) < nC then cl := Stabilizer(cl, o, OnSets); fi;
    od;
    if Size(cl) <> Size(Ys) then continue; fi;
    nclosed := nclosed + 1;
    N := Normalizer(PsubC, Ys);
    A := Action(N, orbs, OnSets);
    nh := Size(A);
    if Size(N) <> nh * Size(Ys) then Print("X5 경고 류 ", ci, " 핵의 위수가 |Y|와 다르다\n"); fi;
    dd := DistNum(A, k);
    D := dd[1];
    cX := fail; cexact := true;
    for d in [Maximum(2, D) .. k] do
      found := false;
      if d = 2 and k <= EXH then
        for t in Tuples([1, 2], k) do
          if Size(StabColour(A, k, t, 2)) = 1 and Size(StabInPsub(orbs, t, 2)) = Size(Ys) then found := true; break; fi;
        od;
      else
        for tr in [1 .. NTRY] do
          col := List([1 .. k], x -> Random([1 .. d]));
          if Size(StabColour(A, k, col, d)) = 1 and Size(StabInPsub(orbs, col, d)) = Size(Ys) then found := true; break; fi;
        od;
        if not found then cexact := false; fi;
      fi;
      if found then cX := d; break; fi;
    od;
    flag := "";
    if cX = fail then flag := " cX미정"; elif cX > Maximum(D, 2) then flag := " 주의:cX>max(D,2)"; fi;
    if not dd[2] then flag := Concatenation(flag, " D는 상한"); fi;
    if not cexact then flag := Concatenation(flag, " cX는 상한"); fi;
    Print("X5 류 ", ci, " |Y|=", Size(Y), " k=", k, " |N/Y|=", nh, " D=", D, " cX=", cX, flag, "\n");
    Add(res, [D, cX]);
  od;
  Print("X5 끝: MCAP=", MCAP, " 닫힌 류 ", nclosed, "개, 평가 ", Length(res), "개, (D, cX)의 분포 ", Collected(res), "\n");
fi;
