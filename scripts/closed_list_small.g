# scripts/closed_list_small.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(b,2)(b <= 4)의 닫힌 부분군 켤레류의 목록을 ConjugacyClassesSubgroups로 만들어 verify_closed_list.g가 읽는 CLASSFILE 꼴로 적는다(G 자신은 뺀다).
# 노트 3절 (23)의 점검 (4)(대조 실험)에 쓴다. 닫힘은 H의 궤도를 하나씩 제자리에 두는 G의 원소 전체의 위수가 |H|인지로 가린다.
# 쓰는 법(저장소 맨 위 폴더에서): gap -q -c "LINB := 4; OUTFILE := \"list_b4.g\";" scripts/closed_list_small.g < /dev/null
#   DROPKEY := [위수, 궤도 크기의 오름차순 목록]; 을 더 주면 그 열쇠의 류 하나(그런 류가 정확히 하나여야 한다)를 뺀 목록을 적는다. 예: DROPKEY := [24, [1, 4, 4, 6]];
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(LINB) then LINB := 4; fi;
if not IsBound(OUTFILE) then OUTFILE := Concatenation("list_b", String(LINB), ".g"); fi;
vecs := NormedRowVectors(F^LINB);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(LINB, 2)), g -> Permutation(g, vecs, OnRight)));
closedreps := [];
for c in ConjugacyClassesSubgroups(G) do
  H := Representative(c);
  if Size(H) = Size(G) then continue; fi;
  st := G;
  for o in Set(List(Orbits(H, [1 .. npts]), Set)) do
    if Size(st) > Size(H) and Length(o) < npts then st := Stabilizer(st, o, OnSets); fi;
  od;
  if Size(st) = Size(H) then Add(closedreps, H); fi;
od;
Print("닫힌 류 ", Length(closedreps) + 1, "개(G 포함)\n");
if IsBound(DROPKEY) then
  pos := Filtered([1 .. Length(closedreps)], i -> Size(closedreps[i]) = DROPKEY[1] and SortedList(List(Orbits(closedreps[i], [1 .. npts]), Length)) = DROPKEY[2]);
  if Length(pos) <> 1 then Error("DROPKEY에 맞는 류가 정확히 하나가 아니다: ", Length(pos), "개"); fi;
  Remove(closedreps, pos[1]);
  Print("뺀 류: 번호 ", pos[1], ", 남은 류 ", Length(closedreps) + 1, "개(G 포함)\n");
fi;
PrintTo(OUTFILE, "CLASSGENS := ", List(closedreps, H -> List(GeneratorsOfGroup(H), g -> ListPerm(g, npts))), ";\n");
Print("적음: ", OUTFILE, "\n");
QUIT_GAP(0);
