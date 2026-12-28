# scripts/check_linear_duality_clin.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(LINB,2)의 점에서 닫힌 부분군 류마다 쌍대(역전치) 군 (g^-1)^T의 켤레류를 찾는다(노트 3절 (23)의 (16)).
# 점에서 닫힘은 H-궤도를 하나씩 제자리에 두는 GL(LINB,2)의 원소가 H뿐이라는 뜻이다. 쌍대 군이 점에서 닫혔으면 그 켤레류가 닫힌 류 목록의 몇 번인지 찾는다.
# 입력: LINB = 2, 3, 4이면 GL(LINB,2)의 부분군 켤레류를 모두 만든다(scripts/check_linear_closed.g와 같은 방법이라 번호가 같다).
#   LINB = 5이면 CLASSFILE(notes/linear_closed_classes_b5.g; CLASSGENS는 닫힌 류 210개의 점 순열 생성원 목록)을 읽는다. G 자신은 목록에 없다(자기쌍대).
# 출력: 닫힌 류마다 "DC b=.. 류=i |H|=.. 궤도수=.. 궤도크기=[..] 쌍대=j"(j는 쌍대가 점에서 닫힌 류의 번호, 점에서 닫히지 않았으면 "열림"),
#   끝에 "DC 요약". 번호와 (|H|, 궤도 길이)는 notes/check_linear_closed_output.txt의 LIN 줄과 scripts/check_linear_duality_clin.py가 견준다.
# 옵션: LINB(기본 4), CLASSFILE(LINB = 5에서 필요).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "LINB := 5; CLASSFILE := \"notes/linear_closed_classes_b5.g\";" scripts/check_linear_duality_clin.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
F := GF(2);
if not IsBound(LINB) then LINB := 4; fi;
# 같은 번호를 얻으려고 scripts/check_linear_closed.g와 같은 난수 시작값을 쓴다(부분군 켤레류의 나열 순서가 난수에 기댄다).
Reset(GlobalMersenneTwister, 20261227);
vecs := NormedRowVectors(F^LINB);
npts := Length(vecs);
basis := IdentityMat(LINB, F);
G := Group(List(GeneratorsOfGroup(GL(LINB, 2)), g -> Permutation(g, vecs, OnRight)));
if IsBound(CLASSFILE) then
  Read(CLASSFILE);
  reps := List(CLASSGENS, gl -> Group(Concatenation([()], List(gl, l -> PermList(l)))));
else
  reps := List(ConjugacyClassesSubgroups(G), Representative);
fi;
OrbSig := function(H)
  return [Size(H), SortedList(List(Orbits(H, [1 .. npts]), Length))];
end;
IsPointClosed := function(H)
  local orbs, st, o;
  orbs := Set(List(Orbits(H, [1 .. npts]), Set));
  st := G;
  for o in orbs do
    if Size(st) > Size(H) then st := Stabilizer(st, o, OnSets); fi;
  od;
  return Size(st) = Size(H);
end;
MatOf := function(g)
  return List(basis, e -> vecs[Position(vecs, e)^g]);
end;
DualOf := function(S)
  return Group(List(GeneratorsOfGroup(S), g -> Permutation(TransposedMat(MatOf(g)^-1), vecs, OnRight)), ());
end;
closedIdx := Filtered([1 .. Length(reps)], i -> IsPointClosed(reps[i]));
sigOf := List(reps, OrbSig);
FindClosed := function(S)
  local sg, i;
  sg := OrbSig(S);
  for i in closedIdx do
    if sigOf[i] = sg and IsConjugate(G, reps[i], S) then return i; fi;
  od;
  return fail;
end;
nself := 0; nopen := 0; npair := 0; nlost := 0;
for i in closedIdx do
  Hd := DualOf(reps[i]);
  if IsPointClosed(Hd) then
    j := FindClosed(Hd);
    if j = fail then nlost := nlost + 1; js := "목록에 없음"; else js := String(j); fi;
    if j = i then nself := nself + 1; fi;
    if j <> fail then npair := npair + 1; fi;
  else
    nopen := nopen + 1; js := "열림";
  fi;
  Print("DC b=", LINB, " 류=", i, " |H|=", Size(reps[i]), " 궤도수=", Length(sigOf[i][2]), " 궤도크기=", sigOf[i][2], " 쌍대=", js, "\n");
od;
Print("DC 요약 b=", LINB, ": 닫힌 류 ", Length(closedIdx), "개(목록의 류 ", Length(reps), "개), 쌍대도 닫힌 류 ", npair, "개(자기쌍대 ", nself, "개), 쌍대가 점에서 안 닫힌 류 ", nopen, "개, 목록에서 못 찾은 류 ", nlost, "개\n");
QUIT_GAP(0);
