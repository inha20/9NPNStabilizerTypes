# scripts/check_linear_gl_duality.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(MD,2)의 부분군 켤레류 위에서 쌍대(역전치) 대응 g -> (g^-1)^T를 계산한다(노트 3절 (23)의 (15)).
# 입력: scripts/enum_gl_subgroup_classes.g가 만든 류 목록 파일(CLASSFILE; GLCLASSES가 점 순열의 생성원 목록이다).
# 출력: DUAL 줄. 류의 수, 쌍대의 쌍대가 제자리인지, 위수를 지키는지, 자기쌍대인 류의 수, IDS로 준 번호의 쌍대 번호.
#   쌍대 류가 목록의 어느 류인지는 [위수, 점의 궤도 길이들, 직선의 궤도 길이들]이 같은 류와만 IsConjugate로 견주어 가린다.
# 옵션: MD(기본 5), CLASSFILE(기본 "gl_subgroup_classes.g"), IDS(기본 []; 쌍대 번호를 줄 류의 번호들), OUTFILE(기본 ""; 주면 DUAL := [...]을 쓴다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "MD := 5; CLASSFILE := \"gl5_classes.g\"; IDS := [118, 233, 464];" scripts/check_linear_gl_duality.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(MD) then MD := 5; fi;
if not IsBound(CLASSFILE) then CLASSFILE := "gl_subgroup_classes.g"; fi;
if not IsBound(IDS) then IDS := []; fi;
if not IsBound(OUTFILE) then OUTFILE := ""; fi;
Read(CLASSFILE);
F := GF(2);
vecs := NormedRowVectors(F^MD);
n := Length(vecs);
basis := IdentityMat(MD, F);
G5 := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
lines := Set(List(Subspaces(F^MD, 2), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v)))));
Sig := function(S)
  return [Size(S), SortedList(List(Orbits(S, [1 .. n]), Length)), SortedList(List(Orbits(S, lines, OnSets), Length))];
end;
cls := List(GLCLASSES, l -> Group(List(l, PermList), ()));
sigs := List(cls, Sig);
# 점 위 순열 g에서 행렬(행벡터에 오른쪽에서 곱한다)을 되찾고 역전치를 다시 점 위 순열로 쓴다.
MatOf := function(g)
  return List(basis, e -> vecs[Position(vecs, e)^g]);
end;
DualOf := function(S)
  return Group(List(GeneratorsOfGroup(S), g -> Permutation(TransposedMat(MatOf(g)^-1), vecs, OnRight)), ());
end;
FindId := function(S)
  local sg, i;
  sg := Sig(S);
  for i in [1 .. Length(cls)] do
    if sigs[i] = sg and IsConjugate(G5, cls[i], S) then return i; fi;
  od;
  return fail;
end;
dual := List([1 .. Length(cls)], i -> FindId(DualOf(cls[i])));
Print("DUAL 류 ", Length(cls), "개의 쌍대 대응을 계산했다(찾지 못한 류 ", Number(dual, x -> x = fail), "개)\n");
Print("DUAL 쌍대의 쌍대가 제자리인가: ", ForAll([1 .. Length(cls)], i -> dual[dual[i]] = i), "\n");
Print("DUAL 위수를 지키는가: ", ForAll([1 .. Length(cls)], i -> Size(cls[i]) = Size(cls[dual[i]])), "\n");
Print("DUAL 자기쌍대인 류 ", Number([1 .. Length(cls)], i -> dual[i] = i), "개\n");
for i in IDS do
  Print("DUAL 류 ", i, " -> ", dual[i], "\n");
od;
if OUTFILE <> "" then
  PrintTo(OUTFILE, "DUAL := ", dual, ";\n");
fi;
