# scripts/list_linear_closed_gl4.g (Claude가 쓴 코드이고 저자 검토 전이다)
# b = 12의 표본(노트 3절 (23)의 (13))에 쓸 Y의 목록이다. GL(4,2)의 부분군 켤레류 Y 가운데 "Y = cl_3(Y)", 곧 F_2^4의 차원 1, 2, 3인 부분공간 위에서
#   Y-궤도를 하나씩 제자리에 두는 GL(4,2)의 원소가 Y뿐인 류를 센다. 이것이 H = Y (x) GL(3,2) <= GL(12,2)가 닫힌 군일 필요충분조건이다(보조정리 OW와 TS).
# 부분공간 위의 Y-궤도 수 k가 12 이하인 류만 적는다. "텐서 궤도 크기"는 H의 궤도 크기이다: 차원이 d인 부분공간의 Y-궤도 하나는 그 크기에
#   7, 42, 168(F_2^3에서 F_2^d로 가는 전사의 수 d = 1, 2, 3)을 곱한 크기의 H-궤도 하나를 준다. "크기 모두 다름"이 참이면 N_G(H) = H이고 D_lin = 1이다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g scripts/list_linear_closed_gl4.g < /dev/null (몇 초). 류 번호는 ConjugacyClassesSubgroups(GL(4,2))의 번호이다.
#   같은 위수 안의 번호는 실행마다 다를 수 있으니 류는 위수와 텐서 궤도 크기로 가려야 한다.
F := GF(2);
G4 := GL(4, 2);
subs := [];
for d in [1 .. 3] do
  for U in Subspaces(F^4, d) do Add(subs, [d, Set(Elements(U))]); od;
od;
subsets := List(subs, x -> x[2]);
dimof := List(subs, x -> x[1]);
sset := Set(subsets);
act := function(S, g) return Set(List(S, v -> v * g)); end;
# G4가 부분공간 번호에 작용하는 순열 표현
P := Group(List(GeneratorsOfGroup(G4), g -> Permutation(g, sset, act)));
iso := GroupHomomorphismByImagesNC(G4, P, GeneratorsOfGroup(G4), GeneratorsOfGroup(P));
dimsorted := List(sset, S -> First(subs, x -> x[2] = S)[1]);
nsurj := [7, 42, 168];
ccl := ConjugacyClassesSubgroups(G4);
Print("류 ", Length(ccl), "개\n");
cnt := 0;
for i in [1 .. Length(ccl)] do
  Y := Representative(ccl[i]);
  YP := Image(iso, Y);
  orbs := Orbits(YP, [1 .. Length(sset)]);
  k := Length(orbs);
  if k <= 12 then
    # 닫힘: P 안에서 각 궤도를 제자리에 두는 원소
    st := P;
    for o in orbs do if Length(o) < Length(sset) then st := Stabilizer(st, Set(o), OnSets); fi; od;
    sizes := SortedList(List(orbs, o -> Length(o) * nsurj[dimsorted[o[1]]]));
    # 한 궤도 안에 차원이 섞이지 않는지(섞이면 안 된다)
    Assert(0, ForAll(orbs, o -> Length(Set(List(o, p -> dimsorted[p]))) = 1));
    closed := Size(st) = Size(YP);
    if closed then
      cnt := cnt + 1;
      Print("CL #", i, " |Y|=", Size(Y), " k=", k, " 텐서 궤도 크기=", sizes, " 크기 모두 다름=", Length(Set(sizes)) = k, " ", StructureDescription(Y), "\n");
    fi;
  fi;
od;
Print("CL 끝: 닫힌 류(k <= 12) ", cnt, "개\n");
QUIT;
