# scripts/export_linear_classes_orbits.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/enum_gl_subgroup_classes.g가 모은 GL(MD,2)의 부분군 류 가운데 차원 1..MCAP의 부분공간 위에서 닫힌 Y의 궤도를 내보낸다(노트 3절 (23)의 (15)).
# scripts/export_linear_u_orbits.g(m <= 4; ConjugacyClassesSubgroups를 쓴다)와 같은 줄 모양이고 scripts/check_linear_direct_cert.py와 scripts/check_linear_gstab_nauty.py가 읽는다.
# 출력 줄:
#   VEC <색인> <부호>                 F_2^MD의 0이 아닌 벡터(부호 = 좌표를 2진수로 읽은 수, 비트 j-1이 좌표 j)
#   SUB <색인> <차원> <벡터 색인들>   차원 1..MCAP인 부분공간
#   GLORDER <위수>                    GL(MD,2)의 위수
#   CLASS <번호> |Y|=<위수> k=<궤도 수>   (번호는 목록 파일의 류 번호이고 닫힌 류만 나온다)
#   ORB <부분공간 색인들>             위 류의 Y-궤도(k줄)
# 옵션: MD(기본 5), MCAP(기본 3), CLASSFILE(기본 "gl_subgroup_classes.g").
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "MD := 5; MCAP := 3;" scripts/export_linear_classes_orbits.g < /dev/null > exp_5_3.txt
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(MD) then MD := 5; fi;
if not IsBound(MCAP) then MCAP := 3; fi;
if not IsBound(CLASSFILE) then CLASSFILE := "gl_subgroup_classes.g"; fi;
Read(CLASSFILE);
F := GF(2);
vecs := NormedRowVectors(F^MD);
G5 := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
for i in [1 .. Length(vecs)] do
  Print("VEC ", i, " ", Sum([1 .. MD], j -> Int(vecs[i][j]) * 2^(j - 1)), "\n");
od;
subsOf := function(d)
  return Set(List(Subspaces(F^MD, d), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v)))));
end;
subs := Concatenation(List([1 .. MCAP], subsOf));
sdim := Concatenation(List([1 .. MCAP], d -> List(subsOf(d), s -> d)));
nsubs := Length(subs);
for i in [1 .. nsubs] do Print("SUB ", i, " ", sdim[i], " ", subs[i], "\n"); od;
hom := ActionHomomorphism(G5, subs, OnSets);
Psub := Image(hom);
Print("GLORDER ", Size(Psub), "\n");
nout := 0;
for ci in [1 .. Length(GLCLASSES)] do
  if Length(GLCLASSES[ci]) = 0 then Y := Group(()); else Y := Group(List(GLCLASSES[ci], l -> PermList(l))); fi;
  Ys := Image(hom, Y);
  orbs := List(Orbits(Ys, [1 .. nsubs]), Set);
  SortBy(orbs, o -> [Length(o), o[1]]);
  cl := Psub;
  for o in orbs do
    if Size(cl) > Size(Ys) and Length(o) < nsubs then cl := Stabilizer(cl, o, OnSets); fi;
  od;
  if Size(cl) <> Size(Ys) then continue; fi;
  nout := nout + 1;
  Print("CLASS ", ci, " |Y|=", Size(Y), " k=", Length(orbs), "\n");
  for o in orbs do Print("ORB ", o, "\n"); od;
od;
Print("EXPORT 끝 ", nout, "\n");
