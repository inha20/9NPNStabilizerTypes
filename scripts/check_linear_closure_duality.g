# scripts/check_linear_closure_duality.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16): GL(MD,2)의 부분군 H마다 d차원 부분공간 위의 H-궤도를 하나씩 제자리에 두는 원소 전체 C_d(H)(d차원 닫힘)를 구하고
#   C_d(H) = C_(MD-d)(H)인지 견준다(d = 1이면 점과 초평면). C_1(H) = C_(MD-1)(H)는 점과 초평면의 결합행렬이 가역이라는 사실에서 나온다(노트의 명제 CD의 증명).
#   d >= 2의 같음은 Kantor의 정리(노트에서 인용; 이 노트에서 증명하지 않았다)에서 나오고, 이 스크립트가 MD = 3, 4, 5에서 시험한다.
# 입력: CLASSFILE를 주면 scripts/enum_gl_subgroup_classes.g가 만든 류 목록(GLCLASSES; 점 순열의 생성원 목록)을 읽고, 없으면 GL(MD,2)의 부분군 켤레류를 모두 만든다(MD <= 4).
# 출력: 류마다 "CLD 류=i |H|=.. |C_1|=.. |C_2|=.. ... 같음(d, MD-d)=...", 끝에 "CLD 요약". 같음은 두 닫힘이 같은 부분군인지(위수만이 아니다)이다.
# 옵션: MD(기본 5), CLASSFILE(기본 없음), IDS(기본 전부; 처리할 류 번호들).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "MD := 5; CLASSFILE := \"gl5_classes.g\";" scripts/check_linear_closure_duality.g < /dev/null
#   (gl5_classes.g는 gap -q -o 4g -c "MD := 5; OUTFILE := \"gl5_classes.g\";" scripts/enum_gl_subgroup_classes.g < /dev/null로 먼저 만든다; 80초쯤)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(MD) then MD := 5; fi;
F := GF(2);
Reset(GlobalMersenneTwister, 20261227);
vecs := NormedRowVectors(F^MD);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
if IsBound(CLASSFILE) then
  Read(CLASSFILE);
  reps := List(GLCLASSES, l -> Group(List(l, PermList), ()));
else
  reps := List(ConjugacyClassesSubgroups(G), Representative);
fi;
if not IsBound(IDS) then IDS := [1 .. Length(reps)]; fi;
subs := List([1 .. MD - 1], d -> Set(List(Subspaces(F^MD, d), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v))))));
homs := List([1 .. MD - 1], d -> ActionHomomorphism(G, subs[d], OnSets, "surjective"));
# d차원 부분공간 위 H-궤도를 모두 제자리에 두는 G의 원소 전체(G의 부분군)
ClosureD := function(H, d)
  local hom, Hd, st, o;
  hom := homs[d];
  Hd := Image(hom, H);
  st := Image(hom, G);
  for o in Orbits(Hd, [1 .. Length(subs[d])]) do
    if Size(st) > Size(Hd) then st := Stabilizer(st, Set(o), OnSets); fi;
  od;
  return PreImage(hom, st);
end;
t0 := Runtime();
H := fail; C := fail; eqs := fail;
ok := rec(); neq := 0; nclosed := List([1 .. MD - 1], d -> 0); ncap2 := 0; nbad := 0;
for i in IDS do
  H := reps[i];
  C := List([1 .. MD - 1], d -> ClosureD(H, d));
  eqs := List([1 .. QuoInt(MD, 2)], d -> C[d] = C[MD - d]);
  if not ForAll(eqs, x -> x) then nbad := nbad + 1; fi;
  for d in [1 .. MD - 1] do
    if Size(C[d]) = Size(H) then nclosed[d] := nclosed[d] + 1; fi;
  od;
  if Size(Intersection(C[1], C[2])) = Size(H) then ncap2 := ncap2 + 1; fi;
  Print("CLD 류=", i, " |H|=", Size(H), " |C_d|=", List(C, Size), " 같음(d, ", MD, "-d)=", eqs, "\n");
od;
Print("CLD 요약 MD=", MD, ": 처리한 류 ", Length(IDS), "개, C_d = C_", MD, "-d가 어긋난 류 ", nbad, "개, C_d(H) = H인 류의 수 d=1..", MD - 1, ": ", nclosed, ", C_1 교 C_2 = H인 류 ", ncap2, "개, ", Runtime() - t0, " ms\n");
QUIT_GAP(0);
