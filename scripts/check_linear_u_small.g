# scripts/check_linear_u_small.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (14): H = Y (x) GL(W) <= GL(V), V = X (x) W(dim X = UD = m, dim W = w, m != w)의 닫힘, 궤도 수 k, |N/H|, D_lin을
#   텐서곱을 만들지 않고 X의 0이 아닌 부분공간(차원 1, ..., MCAP = min(m, w)) 위의 GL(X) 작용만으로 센다.
# 근거는 보조정리 TS′, OW(노트 3절 (23)의 (13), (14)): H-궤도는 그 부분공간 위의 Y-궤도와 일대일이고, H가 G = GL(V)에서 닫힐 필요충분조건은
#   Y가 그 Y-궤도를 하나씩 제자리에 두는 GL(X)의 원소 전체와 같은 것이다. 닫힌 H에서 N_G(H)는 궤도 분할을 지키는 G의 원소 전체이고,
#   궤도 크기 집합이 계수(= 부분공간의 차원)마다 서로소이면 N_G(H) = N_GL(X)(Y) (x) GL(W)이다. 서로소가 아니면 N_G(H)가 T = GL(X) (x) GL(W) 밖으로 커질 수 있으므로
#   여기서 센 |N/H|와 D는 N_T(H)의 값이고 D_lin의 하한이다(N이 클수록 구별수는 줄지 않는다). WW를 주면 줄 끝에 서로소 여부를 적는다.
# 하는 일: GL(X)의 부분군 켤레류를 모두 훑어, 궤도 분할이 다른 것마다 닫힘 cl(Y)(그 궤도를 하나씩 제자리에 두는 원소 전체)를 구하고
#   닫힌 군마다 k, |N/Y|, D를 한 줄에 적는다. 닫히지 않은 Y는 닫힘과 궤도가 같으므로 그 닫힘의 류 하나로 센다. 켤레인 닫힌 군이 두 번 나오지 않게
#   (닫힘의 위수, N의 위수, 궤도의 (차원, 크기) 목록)이 같은 류는 합친다(켤레가 아닌데 합쳐질 수 있으나 이 표본에서는 YZ 방법의 류 수와 같았다).
# D는 N/Y가 k개 궤도 위에서 갖는 구별수이다. k <= 14이면 모든 2-색칠을 훑어 정확히 세고, k가 크면 무작위 색칠(RTRIES번)만 쓴다.
#   줄 끝의 "(정확)"은 값이 정해졌다는 뜻이고 "(이하)"는 상한만 구했다는 뜻이다. c_lin은 세지 않는다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "UD := 3; MCAP := 3; WW := 4;" scripts/check_linear_u_small.g < /dev/null (몇 초)
#   UD(= m, 기본 3), MCAP(부분공간 차원의 상한 min(m, w), 기본 UD), WW(= w, 옵션; 주면 H-궤도 크기 |O| sigma_d(w)와 서로소 여부를 적는다),
#   VERB(기본 true), RTRIES(기본 3000). w >= m이면 MCAP = UD이고 차원 UD인 부분공간 하나(X 자신)가 크기 sigma_UD(w)의 궤도 하나를 더한다.
# 이 스크립트는 YZ 방법(scripts/search_linear_b6.g)이 G 안의 점 위에서 센 k, |N/H|, D를 부분공간 위의 작용만으로 독립으로 다시 세는 것이다.
# 출력의 류 줄은 열쇠(닫힘의 위수, N의 위수, 궤도의 (차원, 크기) 목록) 순으로 정렬해 실행마다 같다(GAP의 부분군 류 순서는 같은 위수의 류에서 달라진다).
SizeScreen([100000, 24]);
if not IsBound(UD) then UD := 3; fi;
if not IsBound(MCAP) then MCAP := UD; fi;
if not IsBound(VERB) then VERB := true; fi;
if not IsBound(RTRIES) then RTRIES := 3000; fi;
F := GF(2);
vecs := Filtered(Elements(F^UD), v -> not IsZero(v));
npts := Length(vecs);
G := GL(UD, 2);
P := Action(G, vecs, OnRight);
subsOf := function(d)
  return List(Subspaces(F^UD, d), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v))));
end;
subs := Concatenation(List([1 .. MCAP], subsOf));
subdim := Concatenation(List([1 .. MCAP], d -> List(subsOf(d), s -> d)));
nsubs := Length(subs);
Psub := Action(P, subs, OnSets);
Print("U-small: UD = ", UD, ", MCAP = ", MCAP, ", |GL| = ", Size(Psub), ", 부분공간 ", nsubs, "개\n");

# 구별수: Q가 k점 위에서 갖는 구별수(2-색칠 가운데 안정자군이 자명한 것이 있는가를 먼저 본다)
TrivStab := function(Q, col)
  return Size(Stabilizer(Q, col, Permuted)) = 1;
end;
HasDist2Exact := function(Q, k)
  local t, col;
  for t in Tuples([1, 2], k) do
    if TrivStab(Q, t) then return true; fi;
  od;
  return false;
end;
HasDistRand := function(Q, k, d)
  local t, col;
  for t in [1 .. RTRIES] do
    col := List([1 .. k], i -> Random([1 .. d]));
    if TrivStab(Q, col) then return true; fi;
  od;
  return false;
end;
DistSmall := function(Q, k)
  local d, ok;
  if Size(Q) = 1 then return [1, "정확"]; fi;
  for d in [2 .. k] do
    if k <= 14 and d = 2 then
      if HasDist2Exact(Q, k) then return [2, "정확"]; fi;
    else
      if HasDistRand(Q, k, d) then
        if d = 2 then return [2, "정확"]; fi;
        # d >= 3에서 찾음: d - 1 색은 k <= 14에서만 모든 색칠을 훑었다
        if k <= 14 and d = 3 then return [3, "정확"]; fi;
        return [d, "이하"];
      fi;
    fi;
  od;
  return [k, "이하"];
end;

sigma := function(d, w)
  return Product(List([0 .. d - 1], i -> 2^w - 2^i));
end;

# StructureDescription은 같은 군이라도 생성원에 따라 다른 글을 줄 수 있어서 위수 2000 이하는 SmallGroup 라이브러리의 같은 군으로 바꿔 쓴다(실행마다 같은 글이 나온다)
NameOf := function(G0)
  if Size(G0) <= 2000 and Size(G0) <> 1024 then
    return StructureDescription(SmallGroup(IdGroup(G0)));
  fi;
  return StructureDescription(G0);
end;

ccl := ConjugacyClassesSubgroups(Psub);
Print("U-small: 부분군 류 ", Length(ccl), "개\n");
seen := [];
seensig := [];
key := [];   # 아래 반복문의 람다가 쓰는 전역 변수라서 읽을 때 경고가 나지 않게 미리 묶어 둔다
recs := [];
nclosed := 0;
dist := rec();
for i in [1 .. Length(ccl)] do
  Y := Representative(ccl[i]);
  orbs := List(Orbits(Y, [1 .. nsubs]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  key := Set(orbs);
  # 같은 궤도 분할은 닫힘이 같으므로 한 번만 본다(닫히지 않은 Y에서 나온 분할이면 그 닫힘을 평가한다)
  if key in seen then continue; fi;
  AddSet(seen, key);
  cl := Psub;
  for o in orbs do
    if Size(cl) > Size(Y) then cl := Stabilizer(cl, o, OnSets); fi;
  od;
  # cl = 궤도를 하나씩 제자리에 두는 원소들의 군이다(위 반복은 모든 궤도를 차례로 안정화한다)
  nclosed := nclosed + 1;
  N := Stabilizer(Psub, key, OnSetsDisjointSets);
  A := Action(N, key, OnSets);
  nh := Size(N) / Size(cl);
  if Size(A) <> nh then Print("U-small 오류: 핵이 닫힘이 아님 ", i, "\n"); fi;
  Y := cl;
  # 켤레인 닫힌 군을 한 번만 세려고 열쇠(닫힘의 위수, N의 위수, 궤도의 (차원, 크기) 목록)가 같은 것은 건너뛴다(YZ 방법의 열쇠와 같은 구실; 켤레가 아닌데 열쇠가 같은 류를 합칠 수 있다)
  sig := [Size(cl), Size(N), SortedList(List(key, o -> [subdim[o[1]], Length(o)]))];
  if sig in seensig then nclosed := nclosed - 1; continue; fi;
  AddSet(seensig, sig);
  k := Length(key);
  dd := DistSmall(A, k);
  szs := "";
  sep := "";
  if IsBound(WW) then
    # 궤도 크기와 계수별 크기 집합의 서로소 조건
    ds := Set(List(key, o -> subdim[o[1]]));
    bydim := List(ds, d -> Set(List(Filtered(key, o -> subdim[o[1]] = d), o -> Length(o) * sigma(d, WW))));
    sep := true;
    for a in [1 .. Length(bydim)] do for b in [a + 1 .. Length(bydim)] do
      if Length(Intersection(bydim[a], bydim[b])) > 0 then sep := false; fi;
    od; od;
    szs := SortedList(List(key, o -> Length(o) * sigma(subdim[o[1]], WW)));
  fi;
  s := Concatenation(String(dd[1]), ":", dd[2]);
  if not IsBound(dist.(s)) then dist.(s) := 0; fi;
  dist.(s) := dist.(s) + 1;
  line := Concatenation("U-small UD=", String(UD), " MCAP=", String(MCAP), " |Y|=", String(Size(Y)), " ", NameOf(Y), " k=", String(k), " |N/Y|=", String(nh), " D=", String(dd[1]), "(", dd[2], ")");
  if IsBound(WW) then line := Concatenation(line, " w=", String(WW), " 궤도크기=", String(szs), " 크기집합서로소=", String(sep)); fi;
  Add(recs, [sig, line]);
od;
# GAP의 부분군 류 순서는 같은 위수의 류에서 실행마다 달라지므로 열쇠(닫힘의 위수, N의 위수, 궤도의 (차원, 크기) 목록) 순으로 적는다
SortBy(recs, r -> r[1]);
if VERB then for r in recs do Print(r[2], "\n"); od; fi;
Print("U-small 끝: 닫힌 류 ", nclosed, "개, (D:정확도) 분포 ", dist, "\n");
