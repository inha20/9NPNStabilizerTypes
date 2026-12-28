# scripts/export_linear_u_orbits.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(UD,2)의 닫힌 부분군 류 Y(부분공간 차원 1..MCAP 위 궤도로 닫힌 것)를 모아 궤도를 내보낸다(scripts/check_linear_u_small.g와 같은 류 목록이다).
# 이 내보내기는 scripts/check_linear_xlevel.py가 읽는다(노트 3절 (23)의 (14)). 닫히지 않은 Y는 같은 궤도 분할을 가진 닫힌 류로 센다.
# 옵션: UD(= m, 기본 3), MCAP(= min(m, w), 기본 UD).
# 류 번호와 ORB 줄은 실행마다 같다: 류의 대표는 궤도 분할의 G-궤도에서 사전식으로 가장 작은 분할이고, 류는 (|Y|, k, |N/Y|, 궤도의 (차원, 크기) 목록) 순이다.
# 출력 줄:
#   VEC <색인> <부호>                 F_2^UD의 0이 아닌 벡터(부호 = 좌표를 2진수로 읽은 수, 비트 j-1이 좌표 j)
#   SUB <색인> <차원> <벡터 색인들>   차원 1..MCAP인 부분공간
#   CLASS <번호> |Y|=<닫힘의 위수> k=<궤도 수> |N/Y|=<..> D=<..>   (D는 N/Y가 k개 궤도에 일으키는 작용의 구별수: k <= 14이면 정확, 아니면 무작위로 찾은 상한)
#   ORB <부분공간 색인들>             위 류의 Y-궤도(k줄)
# 사용법: gap -q -o 2g -c "UD := 4; MCAP := 3;" scripts/export_linear_u_orbits.g < /dev/null > exp_4_3.txt
SizeScreen([100000, 24]);
if not IsBound(UD) then UD := 3; fi;
if not IsBound(MCAP) then MCAP := UD; fi;
F := GF(2);
vecs := Filtered(Elements(F^UD), v -> not IsZero(v));
npts := Length(vecs);
G := GL(UD, 2);
P := Action(G, vecs, OnRight);
for i in [1 .. npts] do
  Print("VEC ", i, " ", Sum([1 .. UD], j -> Int(vecs[i][j]) * 2^(j - 1)), "\n");
od;
subsOf := function(d)
  return List(Subspaces(F^UD, d), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v))));
end;
subs := Concatenation(List([1 .. MCAP], subsOf));
subdim := Concatenation(List([1 .. MCAP], d -> List(subsOf(d), s -> d)));
nsubs := Length(subs);
for i in [1 .. nsubs] do Print("SUB ", i, " ", subdim[i], " ", subs[i], "\n"); od;
Psub := Action(P, subs, OnSets);
TrivStab := function(Q, col) return Size(Stabilizer(Q, col, Permuted)) = 1; end;
DistSmall := function(Q, k)
  local d, t, col, ok, tr;
  if Size(Q) = 1 then return 1; fi;
  for d in [2 .. k] do
    if k <= 14 and d = 2 then
      for t in Tuples([1, 2], k) do if TrivStab(Q, t) then return 2; fi; od;
    else
      for tr in [1 .. 3000] do
        col := List([1 .. k], x -> Random([1 .. d]));
        if TrivStab(Q, col) then return d; fi;
      od;
    fi;
  od;
  return k;
end;
# 같은 류의 대표원은 GAP이 실행마다 다르게 고르므로 번호와 궤도 목록이 흔들리지 않게 정규형을 쓴다.
#   궤도 분할(부분공간 색인 집합들의 집합)의 G-궤도에서 사전식으로 가장 작은 것을 그 류의 대표 분할로 삼고, 류를 (|Y|, k, |N/Y|, 궤도의 (차원, 크기) 목록) 순으로 늘어놓는다
#   (m <= 4에서는 이 열쇠가 류마다 다르다). 닫히지 않은 Y는 같은 궤도 분할을 가진 닫힌 류 하나로 센다(닫힘의 류).
Reset(GlobalMersenneTwister, 20261228);
ccl := ConjugacyClassesSubgroups(Psub);
seen := []; recs := [];
for i in [1 .. Length(ccl)] do
  Y := Representative(ccl[i]);
  canon := Minimum(Orbit(Psub, Set(List(Orbits(Y, [1 .. nsubs]), Set)), OnSetsDisjointSets));
  if canon in seen then continue; fi;
  AddSet(seen, canon);
  orbs := ShallowCopy(canon);
  SortBy(orbs, o -> [Length(o), o[1]]);
  cl := Psub;
  for o in orbs do cl := Stabilizer(cl, o, OnSets); od;
  N := Stabilizer(Psub, canon, OnSetsDisjointSets);
  A := Action(N, orbs, OnSets);
  nh := Size(N) / Size(cl);
  k := Length(orbs);
  Add(recs, [[Size(cl), k, nh, SortedList(List(orbs, o -> [subdim[o[1]], Length(o)]))], DistSmall(A, k), orbs]);
od;
SortBy(recs, r -> r[1]);
for i in [1 .. Length(recs)] do
  Print("CLASS ", i, " |Y|=", recs[i][1][1], " k=", recs[i][1][2], " |N/Y|=", recs[i][1][3], " D=", recs[i][2], "\n");
  for o in recs[i][3] do Print("ORB ", o, "\n"); od;
od;
Print("EXPORT 끝 ", Length(recs), "\n");
