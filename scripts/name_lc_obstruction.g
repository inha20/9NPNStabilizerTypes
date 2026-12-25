# name_lc_obstruction.g
# =====================
# scripts/analyze_lc_obstruction.py --gap-out 파일.g 가 낸 OBSTRUCT (유형마다 N~ 의 "국소 장애물군" X_Delta 의 생성원)를 읽어
# 군의 위수, Delta 위 궤도, 원시성, 가해성, 2-군 여부, 이름(StructureDescription)과
# "Delta 위에 정칙 부분집합이 없다"(모든 부분집합의 안정화군이 자명하지 않다)는 것을 GAP 의 궤도 계산으로 다시 확인해 낸다.
#
# 실행 (저장소 맨 위 폴더에서):
#   gap -q -o 4g -c 'Read("파일.g"); Read("scripts/name_lc_obstruction.g"); NameObstructions(OBSTRUCT); QUIT;' < /dev/null
#
# 출력 (한 줄 = 유형 하나):
#   X m ci |A| kk d |X| [Delta 위 궤도 길이] 이행적 원시성 가해 2군 "이름" 정칙부분집합이없다 ID_위수_번호
#     원시성 = true/false(이행적일 때만) 또는 intrans(이행적이 아님). 이름은 위수 3000 이하만 StructureDescription 으로, 그 위는 "order N".
#     StructureDescription 은 같은 군에도 실행마다 다른 표기를 낼 수 있어(실제로 같은 입력에서 위수 64 한 군이 두 표기로 나왔다) 군을 가를 때는 쓰지 않고,
#     ID_위수_번호 = SmallGroup 라이브러리의 IdGroup (위수 2000 이하이고 IdGroupsAvailable 일 때; 아니면 ID_none. 위수 1344 는 식별이 구현되어 있지 않다)로 센다.
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

SizeScreen([100000, 24]);

NameObstructions := function(L)
  local r, gens, X, d, orbs, trans, prim, name, noreg, ord, idg;
  for r in L do
    d := r[5];
    gens := List(r[7], PermList);
    if Length(gens) = 0 then X := Group(()); else X := Group(gens); fi;
    if Size(X) <> r[6] then Error("위수가 다르다: ", r); fi;
    ord := Size(X);
    orbs := SortedList(List(Orbits(X, [1..d]), Length));
    trans := Length(orbs) = 1;
    if trans then prim := IsPrimitive(X, [1..d]); else prim := "intrans"; fi;
    if ord <= 3000 then name := StructureDescription(X); else name := Concatenation("order ", String(ord)); fi;
    # 모든 부분집합의 안정화군이 자명하지 않다 <=> 길이 |X| 인 궤도가 없다
    noreg := ForAll(Orbits(X, Combinations([1..d]), OnSets), o -> Length(o) < ord);
    if ord <= 2000 and ord <> 1024 and IdGroupsAvailable(ord) then idg := Concatenation("ID_", String(ord), "_", String(IdGroup(X)[2]));
    else idg := "ID_none"; fi;
    Print("X ", r[1], " ", r[2], " ", r[3], " ", r[4], " ", d, " ", ord, " ", orbs, " ", trans, " ", prim, " ",
          IsSolvable(X), " ", ForAll(Factors(ord), p -> p = 2), " \"", name, "\" ", noreg, " ", idg, "\n");
  od;
end;
