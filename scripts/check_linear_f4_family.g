# scripts/check_linear_f4_family.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (11): H = GammaL(r, q) (x) GL(2,2) <= GL(4 r e, 2)를 직접 구성해 명제 GQ(q = 4)의 증명이 쓰는 사실을 점검하고, q = 8에서 같은 집합이 다른 값을 주는지 본다.
# 쓰는 기호: q = 2^e(FE = e), X = F_q^r(FR = r), V = X (+) X(벡터 (x, y) = x (x) e_1 + y (x) e_2, 차원 b = 2 r e), Seg = {(x,0), (0,x), (x,x) : x != 0},
#   dep = {(x, lam x) : x != 0, lam in F_q \ F_2}, Gen = 나머지(x, y가 F_q 위 일차독립인 쌍). H의 생성원은 GL(r,q)의 생성원(F_2 위 행렬로 펼쳐 (x,y)에 같이 작용),
#   프로베니우스(좌표마다 제곱), 자리 바꿈 (x,y) -> (y,x), 전단 (x,y) -> (x+y, y)이다(마지막 둘이 GL(2,2) = S_3을 생성).
# 확인하는 것: (1) |H| = |GL(r,q)| * e * 6. (2) H의 궤도가 셋이고 크기가 Seg = 3 (q^r - 1), dep = (q - 2)(q^r - 1), Gen = (q^r - 1)(q^r - q)이며 위 정의의 세 집합이 각각 한 궤도이다.
#   (3) DOSTAB(기본 true)이면 G = GL(2 r e, 2) 안에서: Stab_G(Seg)의 위수가 |GL(r e, 2)| * 6(= 보조정리 TS (i)의 T)이고 H를 품는 것, 닫힘(Stab_G(Seg) 안에서 dep을 제자리에 두는 원소 전체)의 위수가 |H|인지(H가 닫혔는지).
#   (4) DOSTABDEP(기본 true)이면 dep과 Gen의 G 안 집합 안정자군의 위수와 |H|의 비. q = 4에서는 둘 다 |H|보다 크다(명제 GQ (iii)의 증명이 쓰는 사실). q = 8, r = 2에서는 이 계산이 한도(1500초)에서 끝나지 않아
#   DOSTABDEP := false로 (3)까지만 보고 dep의 안정자군은 scripts/check_linear_dep_aut.py(nauty)로 정했다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'FE := 2; FR := 2;' scripts/check_linear_f4_family.g < /dev/null   (FE := 2; FR := 3, 그리고 FE := 3; FR := 2; DOSTABDEP := false)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(FE) then FE := 2; fi;
if not IsBound(FR) then FR := 2; fi;
if not IsBound(DOSTAB) then DOSTAB := true; fi;
if not IsBound(DOSTABDEP) then DOSTABDEP := true; fi;
q := 2 ^ FE;
d := FR * FE;
F2 := GF(2);
Fq := GF(q);
bas := Basis(Fq);
fr1 := List(bas, b -> Coefficients(bas, b ^ 2));
frX := fr1;
for i in [2 .. FR] do frX := DirectSumMat(frX, fr1); od;
Id := IdentityMat(d, F2);
Z0 := NullMat(d, d, F2);
pair := function(M) return DirectSumMat(M, M); end;
sw := List([1 .. d], i -> Concatenation(Z0[i], Id[i]));
sw := Concatenation(sw, List([1 .. d], i -> Concatenation(Id[i], Z0[i])));
tv := List([1 .. d], i -> Concatenation(Id[i], Id[i]));
tv := Concatenation(tv, List([1 .. d], i -> Concatenation(Z0[i], Id[i])));
vecs := NormedRowVectors(F2 ^ (2 * d));
npts := Length(vecs);
PermOf := function(m) return Permutation(m * One(F2), vecs, OnRight); end;
glgens := List(GeneratorsOfGroup(GL(FR, q)), g -> pair(BlownUpMat(bas, g)));
Hgens := Concatenation(glgens, [pair(frX), sw, tv]);
H := Group(List(Hgens, PermOf));
Print("FAM q=", q, " r=", FR, " b=", 2 * d, " 점 ", npts, "개, |H| = ", Size(H), " (|GL(r,q)| * e * 6 = ", Size(GL(FR, q)) * FE * 6, ": ", Size(H) = Size(GL(FR, q)) * FE * 6, ")\n");
orbs := List(Orbits(H, [1 .. npts]), Set);
Print("FAM H의 궤도 크기 ", SortedList(List(orbs, Length)), ", 예상 ", SortedList([3 * (q ^ FR - 1), (q - 2) * (q ^ FR - 1), (q ^ FR - 1) * (q ^ FR - q)]), "\n");
elX := Tuples(Elements(Fq), FR);
crd := function(x) return Concatenation(List(x, xi -> Coefficients(bas, xi))); end;
posv := function(v) return Position(vecs, v * One(F2)); end;
Seg := []; dep := [];
for x in elX do
  if not IsZero(x) then
    cx := crd(x);
    Add(Seg, posv(Concatenation(cx, 0 * cx)));
    Add(Seg, posv(Concatenation(0 * cx, cx)));
    Add(Seg, posv(Concatenation(cx, cx)));
    for lam in Elements(Fq) do
      if not lam in F2 then Add(dep, posv(Concatenation(cx, crd(lam * x)))); fi;
    od;
  fi;
od;
Seg := Set(Seg); dep := Set(dep);
Print("FAM Seg ", Length(Seg), "개 = 한 궤도: ", Seg in orbs, ", dep ", Length(dep), "개 = 한 궤도: ", dep in orbs, "\n");
Gen := Difference([1 .. npts], Union(Seg, dep));
Print("FAM 나머지(Gen) ", Length(Gen), "개 = 한 궤도: ", Gen in orbs, "\n");
if DOSTAB then
  G := Group(List(GeneratorsOfGroup(GL(2 * d, 2)), g -> Permutation(g, vecs, OnRight)));
  Print("FAM |G| = |GL(", 2 * d, ",2)|, 점 ", npts, "개\n");
  t0 := Runtime();
  stSeg := Stabilizer(G, Seg, OnSets);
  Print("FAM Seg의 G 안 안정자군 위수 ", Size(stSeg), " = |GL(", d, ",2)| * 6: ", Size(stSeg) = Size(GL(d, 2)) * 6, ", H 안에 듦: ", IsSubgroup(stSeg, H), " (", Runtime() - t0, " ms)\n");
  t0 := Runtime();
  cl := Stabilizer(stSeg, dep, OnSets);
  Print("FAM 닫힘(Seg와 dep을 모두 제자리에 두는 원소) 위수 ", Size(cl), ", |H| = ", Size(H), ", 닫혔는가: ", Size(cl) = Size(H), " (", Runtime() - t0, " ms)\n");
  if DOSTABDEP then
    for nm in ["dep", "Gen"] do
      if nm = "dep" then S := dep; else S := Gen; fi;
      t0 := Runtime();
      st := Stabilizer(G, S, OnSets);
      Print("FAM ", nm, "의 G 안 안정자군 위수 ", Size(st), ", |H|의 ", Size(st) / Size(H), "배, H 안에 듦: ", IsSubgroup(st, H), " (", Runtime() - t0, " ms)\n");
    od;
  fi;
fi;
QUIT;
