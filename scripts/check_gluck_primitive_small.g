# check_gluck_primitive_small.g
# =============================
# Gluck(1983, Canad. J. Math. 35, "Trivial set-stabilizers in finite permutation groups")의 정리 1을 작은 차수에서 직접 확인한다.
# 질문: 차수 n <= 16 인 원시 순열군 가운데 n 개 점의 멱집합 위에 정칙 궤도가 없는 것
#       (어떤 부분집합의 집합 안정화군도 자명하지 않은 것)은 무엇인가.
# 방법: 정칙 궤도는 길이가 |G| 인 궤도이므로 |G| > 2^n 이면 없다. |G| <= 2^n 이면 모든 부분집합 위의 궤도를 구해 길이 |G| 인 것이 있는지 본다.
# 노트 4절의 "Gluck(1983)" 항목이 이 출력을 쓴다. 웹 도구로 읽은 정리 1의 목록은 문자 인식 오류로 차수 8, 9의 항이 깨져 있었고,
# 이 계산이 그 항의 위수를 정한다. 이것은 목록의 확인이지 정리의 증명이 아니다. 차수 17 이상은 시험하지 않는다.
# 부수로 A_n, S_n 이 아닌 예외의 수와 가장 작은 차수도 센다(Seress의 목록과 견주기 위한 자료이며 그 목록의 표를 열어 본 것은 아니다).
LoadPackage("primgrp");;
SetInfoLevel(InfoPerformance, 0);;
SizeScreen([200, 24]);;

HasRegularOrbitOnSubsets := function(G, n)
  local sz, o;
  sz := Size(G);
  if sz > 2^n then
    return false;
  fi;
  for o in Orbits(G, Combinations([1..n]), OnSets) do
    if Length(o) = sz then
      return true;
    fi;
  od;
  return false;
end;;

exc := [];;
tested := 0;;
for n in [2..16] do
  for i in [1..NrPrimitiveGroups(n)] do
    G := PrimitiveGroup(n, i);;
    tested := tested + 1;
    if not HasRegularOrbitOnSubsets(G, n) then
      Add(exc, [n, i, Size(G), Size(Stabilizer(G, 1)), IsSolvableGroup(G), StructureDescription(G)]);
    fi;
  od;
  Print("degree ", n, " done (", NrPrimitiveGroups(n), " primitive groups)\n");
od;

Print("\nprimitive groups tested (degree 2..16): ", tested, "\n");
Print("groups with NO subset of trivial set-stabilizer: ", Length(exc), "\n");
Print("\nsolvable ones (degree, number in library, |G|, |point stabilizer M|, structure):\n");
for e in exc do
  if e[5] then
    Print("  deg ", e[1], " #", e[2], "  |G|=", e[3], "  |M|=", e[4], "  ", e[6], "\n");
  fi;
od;
Print("number of solvable ones: ", Number(exc, e -> e[5]), "\n");
Print("\nnon-solvable ones:\n");
for e in exc do
  if not e[5] then
    Print("  deg ", e[1], " #", e[2], "  |G|=", e[3], "  |M|=", e[4], "  ", e[6], "\n");
  fi;
od;
Print("number of non-solvable ones: ", Number(exc, e -> not e[5]), "\n");
Print("\nlargest degree with a solvable exception: ",
      Maximum(List(Filtered(exc, e -> e[5]), e -> e[1])), "\n");

# exceptions that are A_n or S_n (order n! or n!/2 in degree n) and the others
IsNatural := e -> e[3] = Factorial(e[1]) or e[3] = Factorial(e[1]) / 2;;
nat := Filtered(exc, IsNatural);;
Print("exceptions that are A_n or S_n: ", Length(nat), "\n");
Print("exceptions that are neither A_n nor S_n: ", Length(exc) - Length(nat),
      ", smallest degree among them: ",
      Minimum(List(Filtered(exc, e -> not IsNatural(e)), e -> e[1])), "\n");
QUIT;
