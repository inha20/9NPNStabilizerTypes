# scripts/count_linear_closed_classes.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (14): GL(UD,2)의 부분군 켤레류를 모두 훑어, 부분공간(차원 1, ..., MCAP) 위의 궤도를 하나씩 제자리에 두는 원소 전체(닫힘)가 Y 자신인 류(닫힌 류)를 센다.
# scripts/export_linear_u_orbits.g와 scripts/check_linear_u_small.g는 (닫힘의 위수, N의 위수, 궤도의 (차원, 크기) 목록)이 같은 류를 하나로 합친다.
#   켤레가 아닌 닫힌 류가 합쳐졌다면 그 목록은 빠진 것이므로, 이 스크립트는 합치지 않고 켤레류를 그대로 센다. 켤레류 하나가 닫힌 류 하나이므로 합칠 일이 없다.
# 줄마다 닫힌 류 하나: CLOSED <번호> |Y|=<위수> k=<궤도 수> |N/Y|=<N의 위수 / Y의 위수> (|Y|, k, |N/Y| 순으로 정렬). 끝 줄: COUNT UD=<..> MCAP=<..> 켤레류 <..>개, 닫힌 류 <..>개.
# 옵션: UD(= m, 기본 4), MCAP(기본 UD).
# 내보내기의 CLASS 줄과 이 출력의 (|Y|, k, |N/Y|) 다중집합이 같은지는 python3 -I scripts/check_linear_xlevel.py compare <내보낸 파일> <이 출력>이 견준다.
# 사용법: gap -q -o 4g -c "UD := 4; MCAP := 3;" scripts/count_linear_closed_classes.g < /dev/null > count_4_3.txt (몇 초)
SizeScreen([100000, 24]);
if not IsBound(UD) then UD := 4; fi;
if not IsBound(MCAP) then MCAP := UD; fi;
F := GF(2);
vecs := Filtered(Elements(F^UD), v -> not IsZero(v));
G := GL(UD, 2);
P := Action(G, vecs, OnRight);
subsOf := function(d)
  return List(Subspaces(F^UD, d), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v))));
end;
subs := Concatenation(List([1 .. MCAP], subsOf));
nsubs := Length(subs);
Psub := Action(P, subs, OnSets);
ccl := ConjugacyClassesSubgroups(Psub);
rows := [];
for i in [1 .. Length(ccl)] do
  Y := Representative(ccl[i]);
  orbs := List(Orbits(Y, [1 .. nsubs]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  cl := Psub;
  for o in orbs do
    if Size(cl) > Size(Y) then cl := Stabilizer(cl, o, OnSets); fi;
  od;
  if Size(cl) = Size(Y) then
    N := Stabilizer(Psub, Set(orbs), OnSetsDisjointSets);
    Add(rows, [Size(Y), Length(orbs), Size(N) / Size(Y)]);
  fi;
od;
Sort(rows);
for i in [1 .. Length(rows)] do
  Print("CLOSED ", i, " |Y|=", rows[i][1], " k=", rows[i][2], " |N/Y|=", rows[i][3], "\n");
od;
Print("COUNT UD=", UD, " MCAP=", MCAP, " 켤레류 ", Length(ccl), "개, 닫힌 류 ", Length(rows), "개\n");
