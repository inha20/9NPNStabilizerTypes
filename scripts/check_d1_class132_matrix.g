# scripts/check_d1_class132_matrix.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (9): A 가 닫혔고 D = 1 인데 "좋은 단일 궤도"(Stab_Γ(o) = K 인 K-궤도 o)가 없는 K 의 정의대로의 점검.
# 저장소의 도우미 함수를 쓰지 않고 행렬에서 곧바로 만든다(서브 에이전트가 찾은 예를 독립으로 다시 확인하려고 썼다).
# 예: m = 4, 행벡터 규약(v -> v*M). A = { [[a,0],[c,d]] : a, d 는 GL(2,2) 의 원소, c 는 임의의 2x2 } = 2차원 부분공간 W = <e1,e2> 의 안정자군(위수 576).
#     K = { [[a,0],[c,d]] : d 는 {I, 두 열을 맞바꾸는 행렬} 의 원소 } (위수 192). Γ = V ⋊ A (위수 9,216), V 는 평행이동군.
# 점검: A 의 닫힘(비영벡터 위의 A-궤도를 모두 제자리에 두는 GL(4,2) 의 원소 전체의 위수가 576 인가), K ∩ V = 1, K-궤도 크기,
#       K 의 닫힘(K-궤도를 모두 제자리에 두는 Γ 의 원소 전체의 위수가 192 인가), N_Γ(K) = K (D = 1), K-궤도의 진부분 합집합마다 |Stab_Γ(U)|.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'Read("scripts/check_d1_class132_matrix.g");' < /dev/null
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
n := 16;
vecs := Elements(F^4);
pos := function(v) return Position(vecs, v); end;
MatPerm := function(M) return PermList(List(vecs, v -> pos(v*M))); end;
TransPerm := function(t) return PermList(List(vecs, v -> pos(v+t))); end;
GL4 := GL(4,2);
Zr := Zero(F);
inA := function(M) return M[1][3] = Zr and M[1][4] = Zr and M[2][3] = Zr and M[2][4] = Zr; end;
Aall := Filtered(Elements(GL4), inA);
Print("|A| = ", Length(Aall), "\n");
A := Group(Aall);
Ap := Group(List(GeneratorsOfGroup(A), MatPerm));
V := Group(List(IdentityMat(4, F), e -> TransPerm(e)));
Gam := ClosureGroup(V, Ap);
Print("|V| = ", Size(V), ", |Γ| = ", Size(Gam), "\n");
Aorb := List(Orbits(Ap, Filtered([1..n], i -> vecs[i] <> Zero(vecs[1]))), Set);
Print("A-궤도(비영벡터) 크기: ", List(Aorb, Length), "\n");
GLp := Group(List(GeneratorsOfGroup(GL4), MatPerm));
Cl := GLp;
for o in Aorb do Cl := Stabilizer(Cl, o, OnSets); od;
Print("|A 의 닫힘| = ", Size(Cl), "  (A 가 닫힌 것은 |A| 와 같을 때)\n");
swap := [[0,1],[1,0]] * One(F);
isK := function(M)
  local d;
  d := [[M[3][3], M[3][4]], [M[4][3], M[4][4]]];
  return inA(M) and (d = IdentityMat(2, F) or d = swap);
end;
Kall := Filtered(Aall, isK);
K := Group(List(Kall, MatPerm));
Print("|K| = ", Size(K), ", K ∩ V 가 자명한가: ", Size(Intersection(K, V)) = 1, "\n");
Korb := List(Orbits(K, [1..n]), Set);
Print("K-궤도 크기: ", List(Korb, Length), "\n");
Cc := Gam;
for o in Korb do Cc := Stabilizer(Cc, o, OnSets); od;
Print("|K-궤도를 모두 제자리에 두는 Γ 의 원소 전체| = ", Size(Cc), "  (K 가 닫힌 것은 |K| 와 같을 때)\n");
Print("|N_Γ(K)| = ", Size(Normalizer(Gam, K)), "  (D = 1 인 것은 |K| 와 같을 때)\n");
k := Length(Korb);
for U in Combinations([1..k]) do
  if U = [] or Length(U) = k or U[1] <> 1 then continue; fi;
  S := Union(Korb{U});
  st := Size(Stabilizer(Gam, S, OnSets));
  Print("K-궤도 합집합 ", List(Korb{U}, Length), " (보수와 같은 군): |Stab_Γ| = ", st, "  |K| 와 같은가: ", st = Size(K), "\n");
od;
Print("단일 궤도 o 마다 |Stab_Γ(o)|: ", List(Korb, o -> Size(Stabilizer(Gam, o, OnSets))), "\n");
QUIT;
