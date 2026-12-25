# check_two_group_no_regular_subset.g
# 점 k 개 위의 2-군 X 가 "정칙 부분집합"(안정화군이 자명한 부분집합)을 갖지 않는 경우를 k <= 8 에서 나열한다.
# 노트 3절 "일반 n (6)" 의 명제 D 가 쓰는 순수 군론 사실이다. (A, K) 가 닫히고 P 가 2-군이면 안 나타남은 N~ 가 O 위에 정칙 부분집합을 갖지 않는 것과 같고(명제 D(b)),
# D_8 블록(점 4개 D 와 그 밖을 모두 고정하는 X 의 원소들이 D 위에 D_8 을 이루는 것)은 그 충분한 이유 하나이다(명제 D(c)).
#
# (1) k <= 7: S_7 의 Sylow 2-부분군 Y = D_8 x C_2 (위수 16, 점 4 + 2 + 1 위의 작용)의 부분군 X 전부에서
#       X 가 정칙 부분집합을 갖지 않는다  <=>  X 가 D_8 블록을 품는다
#     를 센다. k <= 7 점 위의 2-군은 모두 S_7 의 어떤 Sylow 2-부분군(Y 와 켤레)의 부분군과 점 위의 순열군으로 같고(나머지 점은 고정),
#     정칙 부분집합과 D_8 블록은 켤레로 변하지 않으므로 이것은 k <= 7 인 모든 2-군에 대한 결론이다.
# (2) k = 8: S_8 의 2-부분군의 켤레류 전부(위수가 2 의 거듭제곱인 류)에서 정칙 부분집합 여부와 D_8 블록 여부를 센다.
#     정칙 부분집합이 없는데 D_8 블록도 없는 류가 "전체가 한 덩어리인 장애물"이다. 그 류의 위수, IdGroup, 궤도 길이를 출력한다.
# (3) 지수 보조정리(노트 3절 "일반 n (6)"): 2-군 X <= Sym(D) 의 궤도 길이가 2^(j_1), ..., 2^(j_r) 이고 Q = Y_(j_1) x ... x Y_(j_r) (궤도마다 Sylow 2-부분군) 일 때
#     [Q : X] < prod delta_(j_i) 이면 X 에 정칙 부분집합이 없다(delta_j = Y_j 의 부분집합 안정화군의 최소 위수; scripts/check_sylow_power_set.g 가 j <= 4 에서 1, 1, 2, 4, 16 을 센다).
#     (2) 의 켤레류마다 이 판정(전체 D = [1..8] 에서의 판정, 그리고 D 밖을 모두 고정하는 원소들의 D 위 작용에서의 국소 판정)이
#     "정칙 부분집합이 없다" 를 어긋남 없이 내는지(증명의 점검), 정칙 부분집합이 없는 20개 류가 모두 국소 판정으로 설명되는지를 센다.
#
# (4) (2) 의 "정칙 부분집합 없음, D_8 블록 없음" 12개 류가 정확히 어떤 부분군들인지 센다: S_8 의 Sylow 2-부분군 Y_3 = D_8 wr C_2 (위수 128)의 극대부분군(지수 2) 가운데 이행적인 것 6개,
#     그리고 D_8 x D_8 (위수 64, 두 블록 {1..4}, {5..8} 위)의 극대부분군 가운데 궤도가 4 + 4 이고 D_8 블록이 없는 것 9개의 S_8-켤레류를 합치면 그 12개 류가 정확히 나온다.
#
# 실행 (저장소 맨 위 폴더에서; SmallGroups 가 필요하다):
#   gap -q -o 3g scripts/check_two_group_no_regular_subset.g < /dev/null
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

LoadPackage("smallgrp");
SizeScreen([250, 25]);

# X <= Sym([1..k]) 가 정칙 부분집합을 갖는가 (전수).
HasRegSubsetExh := function(X, k)
  local mask, S;
  for mask in [0 .. 2^k - 1] do
    S := Filtered([1 .. k], i -> (QuoInt(mask, 2^(i - 1)) mod 2) = 1);
    if Size(Stabilizer(X, S, OnSets)) = 1 then return true; fi;
  od;
  return false;
end;

# D_8 블록: 점 4개 부분집합 D 로서 D 밖의 점을 모두 고정하는 X 의 원소들이 D 위에 위수 8 인 군을 이루는 것.
HasD8BlockExh := function(X, k)
  local D, comp, Z, act;
  if k < 4 then return false; fi;
  for D in Combinations([1 .. k], 4) do
    comp := Difference([1 .. k], D);
    Z := Stabilizer(X, comp, OnTuples);
    if Size(Z) < 8 then continue; fi;
    act := Action(Z, D, OnPoints);
    if Size(act) = 8 then return true; fi;
  od;
  return false;
end;

# 지수 판정 (scripts/analyze_two_group_absent.g 의 IndexCriterion 과 같다). X 가 2-군일 때 판정이 성립하면 true, 아니면 false, 궤도 길이가 32 이상이면 fail.
DELTA_Y := [1, 1, 2, 4, 16];
IndexCrit := function(X, k)
  local js, o, j;
  js := [];
  for o in List(Orbits(X, [1 .. k]), Length) do
    j := LogInt(o, 2);
    if 2^j <> o then Error("2-군이 아님"); fi;
    Add(js, j);
  od;
  if ForAny(js, j -> j > 4) then return fail; fi;
  return 2^Sum(js, j -> 2^j - 1) / Size(X) < Product(js, j -> DELTA_Y[j + 1]);
end;

# 국소 지수 판정: D 밖의 점을 모두 고정하는 X 의 원소들이 D 위에 하는 작용에 지수 판정이 성립하는 부분집합 D 가 있는가.
HasLocalIndexCrit := function(X, k)
  local mask, D, comp, Z, act;
  for mask in [1 .. 2^k - 1] do
    D := Filtered([1 .. k], i -> (QuoInt(mask, 2^(i - 1)) mod 2) = 1);
    comp := Difference([1 .. k], D);
    Z := Stabilizer(X, comp, OnTuples);
    if Size(Z) = 1 then continue; fi;
    act := Action(Z, D, OnPoints);
    if IndexCrit(act, Length(D)) = true then return true; fi;
  od;
  return false;
end;

# (1) k = 7
Y := SylowSubgroup(SymmetricGroup(7), 2);
Print("(1) S_7 의 Sylow 2-부분군 Y: 위수 ", Size(Y), ", 궤도 길이 ", SortedList(List(Orbits(Y, [1 .. 7]), Length)), "\n");
cl := ConjugacyClassesSubgroups(Y);
n1 := 0; n2 := 0;
for c in cl do
  for Hx in AsList(c) do
    n1 := n1 + 1;
    r := HasRegSubsetExh(Hx, 7);
    b := HasD8BlockExh(Hx, 7);
    if r = b then Error("정칙 부분집합 여부와 D_8 블록 여부가 서로 반대가 아님: |X| = ", Size(Hx)); fi;
    if not r then n2 := n2 + 1; fi;
  od;
od;
Print("    Y 의 부분군 ", n1, "개 가운데 정칙 부분집합이 없는 것 ", n2, "개, 모두 D_8 블록을 품고 정칙 부분집합이 있는 것은 D_8 블록이 없다 (어긋남 0개)\n");

# (2), (3) k = 8
S8 := SymmetricGroup(8);
cl8 := Filtered(ConjugacyClassesSubgroups(S8), c -> IsPrimePowerInt(Size(Representative(c))) and Size(Representative(c)) mod 2 = 0 or Size(Representative(c)) = 1);
Print("(2) S_8 의 2-부분군 켤레류 ", Length(cl8), "개\n");
nNoReg := 0; nNoRegBlk := 0; nNoRegNoBlk := 0; nRegBlk := 0;
badcl := [];
nGlobOk := 0; nGlobBad := 0; nLocOk := 0; nLocBad := 0; nNoRegNotLoc := 0; nNoRegGlob := 0; nNoRegLoc := 0; nNoRegNoBlkGlob := 0; nNoRegNoBlkLoc := 0;
for c in cl8 do
  Hx := Representative(c);
  r := HasRegSubsetExh(Hx, 8);
  b := HasD8BlockExh(Hx, 8);
  g := IndexCrit(Hx, 8);
  l := HasLocalIndexCrit(Hx, 8);
  if g = true then
    if r then nGlobBad := nGlobBad + 1; else nGlobOk := nGlobOk + 1; fi;
  fi;
  if l = true then
    if r then nLocBad := nLocBad + 1; else nLocOk := nLocOk + 1; fi;
  fi;
  if r and b then nRegBlk := nRegBlk + 1; fi;
  if not r then
    nNoReg := nNoReg + 1;
    if g = true then nNoRegGlob := nNoRegGlob + 1; fi;
    if l = true then nNoRegLoc := nNoRegLoc + 1; else nNoRegNotLoc := nNoRegNotLoc + 1; fi;
    if b then nNoRegBlk := nNoRegBlk + 1;
    else
      nNoRegNoBlk := nNoRegNoBlk + 1;
      Add(badcl, c);
      if g = true then nNoRegNoBlkGlob := nNoRegNoBlkGlob + 1; fi;
      if l = true then nNoRegNoBlkLoc := nNoRegNoBlkLoc + 1; fi;
      Print("    정칙 부분집합 없음, D_8 블록 없음: 위수 ", Size(Hx), ", IdGroup ", IdGroup(Hx), ", 궤도 길이 ",
            SortedList(List(Orbits(Hx, [1 .. 8]), Length)), ", 류의 크기 ", Size(c), ", 지수 판정 ", g, ", 국소 지수 판정 ", l, "\n");
    fi;
  fi;
od;
Print("    정칙 부분집합이 없는 류 ", nNoReg, "개: D_8 블록이 있는 것 ", nNoRegBlk, "개, 없는 것 ", nNoRegNoBlk, "개; 정칙 부분집합이 있는데 D_8 블록이 있는 류 ", nRegBlk, "개(이론상 0)\n");
Print("(3) 지수 판정이 성립하는데 정칙 부분집합이 있는 류: 전체 판정 ", nGlobBad, "개, 국소 판정 ", nLocBad, "개(이론상 0); 성립하고 정칙 부분집합이 없는 류: 전체 ", nGlobOk, "개, 국소 ", nLocOk, "개\n");
Print("    정칙 부분집합이 없는 ", nNoReg, "개 류 가운데 전체 판정으로 설명되는 것 ", nNoRegGlob, "개, 국소 판정으로 설명되는 것 ", nNoRegLoc, "개, 국소 판정으로도 설명 안 되는 것 ", nNoRegNotLoc, "개\n");
Print("    D_8 블록이 없는 ", nNoRegNoBlk, "개 류 가운데 전체 판정 ", nNoRegNoBlkGlob, "개, 국소 판정 ", nNoRegNoBlkLoc, "개\n");
# (4) 위의 12개 류의 구조
inBad := function(H)
  local c;
  for c in badcl do
    if Size(Representative(c)) = Size(H) and IsConjugate(S8, Representative(c), H) then return Position(badcl, c); fi;
  od;
  return fail;
end;
Y3 := SylowSubgroup(S8, 2);
D8a := Group((1, 2, 3, 4), (1, 3));
D8b := Group((5, 6, 7, 8), (5, 7));
DD := Group(Concatenation(GeneratorsOfGroup(D8a), GeneratorsOfGroup(D8b)));
cov1 := []; nTr := 0;
for Hx in MaximalSubgroups(Y3) do
  if Length(Orbits(Hx, [1 .. 8])) = 1 then
    nTr := nTr + 1;
    p := inBad(Hx);
    if p = fail then Error("Y_3 의 이행적인 극대부분군이 12개 류에 들지 않음"); fi;
    AddSet(cov1, p);
  fi;
od;
cov2 := []; n44 := 0; n44b := 0;
for Hx in MaximalSubgroups(DD) do
  if SortedList(List(Orbits(Hx, [1 .. 8]), Length)) = [4, 4] then
    n44 := n44 + 1;
    p := inBad(Hx);
    if (p = fail) <> HasD8BlockExh(Hx, 8) then Error("D_8 x D_8 의 극대부분군에서 12개 류 소속과 D_8 블록 여부가 맞지 않음"); fi;
    if p <> fail then n44b := n44b + 1; AddSet(cov2, p); fi;
  fi;
od;
Print("(4) |Y_3| = ", Size(Y3), ", 극대부분군 ", Length(MaximalSubgroups(Y3)), "개 가운데 이행적인 것 ", nTr, "개(모두 12개 류에 든다, 켤레류 ", Length(cov1), "개)\n");
Print("    |D_8 x D_8| = ", Size(DD), ", 극대부분군 ", Length(MaximalSubgroups(DD)), "개 가운데 궤도가 4 + 4 인 것 ", n44, "개, 이 가운데 D_8 블록이 없는 것 ", n44b, "개(모두 12개 류에 든다, 켤레류 ", Length(cov2), "개)\n");
Print("    두 묶음의 켤레류를 합치면 ", Length(Union(cov1, cov2)), "개로 12개 류 ", Length(badcl), "개 전부이다\n");
if Length(Union(cov1, cov2)) <> Length(badcl) then Error("12개 류가 모두 덮이지 않음"); fi;
QUIT;
