# scripts/export_linear_b6_duals.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16): scripts/sample_linear_b6_closed.g가 모은 GL(6,2)의 점에서 닫힌 군 H마다 쌍대(역전치) 군 tau(H)를 만들어
#   (1) 원본과 쌍대가 점에서 닫혔는지, (2) 위수와 점 궤도 수가 같은지를 세고 "DUAL6" 두 줄로 알리며, (3) 쌍대 군의 점 순열 생성원과 위수를 OUTFILE에 쓴다
#   (scripts/check_linear_b6_duality_c.py의 입력). 점은 NormedRowVectors(GF(2)^6)의 63개이고 tau(g)는 g의 행렬의 역행렬의 전치이다.
# 옵션(둘 다 필수): INFILE(표본 파일; CLASSGENS를 담는다), OUTFILE.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 6g -c "INFILE := \"b6_samples.g\"; OUTFILE := \"b6_duals.g\";" scripts/export_linear_b6_duals.g < /dev/null (류 1,076개에서 30초쯤)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(INFILE) or not IsBound(OUTFILE) then Error("옵션 INFILE과 OUTFILE이 필요하다"); fi;
MD := 6;
F := GF(2);
vecs := NormedRowVectors(F^MD);
npts := Length(vecs);
basis := IdentityMat(MD, F);
G := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
allpts := [1 .. npts];
Read(INFILE);
reps := List(CLASSGENS, gl -> Group(Concatenation([()], List(gl, l -> PermList(l)))));
MatOf := function(g)
  return List(basis, e -> vecs[Position(vecs, e)^g]);
end;
DualOf := function(S)
  return Group(List(GeneratorsOfGroup(S), g -> Permutation(TransposedMat(MatOf(g)^-1), vecs, OnRight)), ());
end;
IsPointClosed := function(H)
  local orbs, st, o;
  orbs := Set(List(Orbits(H, allpts), Set));
  st := G;
  for o in orbs do
    if Size(st) > Size(H) then st := Stabilizer(st, o, OnSets); fi;
  od;
  return Size(st) = Size(H);
end;
duals := List(reps, DualOf);
Print("DUAL6 류 ", Length(reps), "개; 원본이 점에서 닫힌 류 ", Number(reps, IsPointClosed), "개; 쌍대가 점에서 닫힌 류 ", Number(duals, IsPointClosed), "개\n");
Print("DUAL6 위수 같음 ", ForAll([1 .. Length(reps)], i -> Size(reps[i]) = Size(duals[i])), ", 궤도 수 같음 ", ForAll([1 .. Length(reps)], i -> Length(Orbits(reps[i], allpts)) = Length(Orbits(duals[i], allpts))), "\n");
PrintTo(OUTFILE, "VECS := ", List(vecs, v -> List(v, IntFFE)), ";\nDUALGENS := ", List(duals, H -> List(GeneratorsOfGroup(H), g -> ListPerm(g, npts))), ";\nORDERS := ", List(reps, Size), ";\n");
Print("SAVED ", OUTFILE, "\n");
QUIT_GAP(0);
