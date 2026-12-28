# scripts/enum_gl_subgroup_classes.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(MD,2)의 위수 ORDMIN 이상인 부분군의 켤레류를 극대부분군을 거듭 따라 내려가며 모두 모은다(노트 3절 (23)의 (15)).
# 방법: 극대부분군의 사슬은 위수가 줄어들기만 하므로 위수 >= ORDMIN인 모든 부분군은 GL(MD,2)에서 시작해 극대부분군 류 대표(MaximalSubgroupClassReps)를 따라 내려가면 닿는다.
#   새로 얻은 부분군이 이미 모은 것과 켤레인지는 불변량 [위수, 점의 궤도 길이들, 직선(2차원 부분공간)의 궤도 길이들]이 같은 것끼리만 IsConjugate로 가른다.
# 점검: GL(3,2)에서 15류, GL(4,2)에서 137류(ConjugacyClassesSubgroups의 값과 같다). GL(5,2)는 ORDMIN = 1에서 1,411류이고 코어 하나로 80초쯤 걸린다.
# 옵션: MD(기본 5), ORDMIN(기본 1), OUTFILE(기본 "gl_subgroup_classes.g"; 생성 파일이라 저장소에 올리지 않는다).
# 출력 파일: GLCLASSES := [[생성원의 점 순열(ListPerm; 점은 NormedRowVectors(GF(2)^MD)의 차례) ...] ...]; GLORDERS := [위수 ...];
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "MD := 5; ORDMIN := 1;" scripts/enum_gl_subgroup_classes.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(MD) then MD := 5; fi;
if not IsBound(ORDMIN) then ORDMIN := 1; fi;
if not IsBound(OUTFILE) then OUTFILE := "gl_subgroup_classes.g"; fi;
F := GF(2);
vecs := NormedRowVectors(F^MD);
G5 := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
Print("ENUM |GL(", MD, ",2)| = ", Size(G5), "\n");
lines := Set(List(Subspaces(F^MD, 2), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v)))));
Sig := function(S)
  return [Size(S), SortedList(List(Orbits(S, [1 .. Length(vecs)]), Length)), SortedList(List(Orbits(S, lines, OnSets), Length))];
end;
known := [G5]; sigs := [Sig(G5)]; queue := [G5];
t0 := Runtime();
nproc := 0;
while Length(queue) > 0 do
  S := Remove(queue, 1);
  nproc := nproc + 1;
  mx := MaximalSubgroupClassReps(S);
  nnew := 0;
  for M in mx do
    if Size(M) < ORDMIN then continue; fi;
    sg := Sig(M);
    dup := false;
    for i in [1 .. Length(known)] do
      if sigs[i] = sg and IsConjugate(G5, known[i], M) then dup := true; break; fi;
    od;
    if not dup then Add(known, M); Add(sigs, sg); Add(queue, M); nnew := nnew + 1; fi;
  od;
od;
Print("ENUM 끝: 위수 >= ", ORDMIN, "인 부분군 류 ", Length(known), "개, 처리한 부분군 ", nproc, "개\n");
ords := List(known, Size);
Print("ENUM 위수별 류의 수(위수, 수): ", List(Collected(ords), x -> [x[1], x[2]]), "\n");
PrintTo(OUTFILE, "# GL(", MD, ",2)의 위수 >= ", ORDMIN, "인 부분군 켤레류 대표의 생성원(생성 파일)\n");
AppendTo(OUTFILE, "GLCLASSES := ", List(known, S -> List(GeneratorsOfGroup(S), g -> ListPerm(g, Length(vecs)))), ";\n");
AppendTo(OUTFILE, "GLORDERS := ", ords, ";\n");
Print("ENUM 저장했다\n");
