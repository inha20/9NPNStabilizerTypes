# scripts/count_closed_A.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(m,2)(m = 3, 4)의 부분군 켤레류 가운데 닫힌 것의 개수. A 가 닫혔다는 것은 A 가 비영벡터 위의 A-궤도를 모두 제자리에 두는 GL(m,2)의 원소 전체와 같다는 것이다(노트 3절 (파)의 명제 V).
# 닫힌 이행군은 GL(m,2) 뿐이다(명제 V(a)).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 2g scripts/count_closed_A.g < /dev/null    (3초)
SizeScreen([100000, 24]);
SetInfoLevel(InfoPerformance, 0);
for M in [3, 4] do
  Gm := GL(M, 2);
  vecs := Elements(GF(2)^M);
  nz := Filtered([1..Length(vecs)], i -> not IsZero(vecs[i]));
  hom := ActionHomomorphism(Gm, vecs, OnRight);
  P := Image(hom);
  cc := ConjugacyClassesSubgroups(P);
  cnt := 0;
  for c in cc do
    A := Representative(c);
    orbs := List(Orbits(A, nz), Set);
    cl := Stabilizer(P, orbs, OnTuplesSets);
    if Size(cl) = Size(A) then cnt := cnt + 1; fi;
  od;
  Print("m=", M, " 부분군 류 ", Length(cc), "개 가운데 닫힌 A 의 류 ", cnt, "개\n");
od;
QUIT;
