# run_m5_n7_mus.g
# ===============
# n = 7 이고 m = 5 인 닫힌 군 H <= B_7 에 나오는 A_mu 전부(열 7개 = 무게 7 의 중복도 mu 가 F_2^5 를 생성; GL(5,2) 켤레류마다 하나)를 직접 세고,
# 각 A_mu 에서 닫혔지만 안 나타나는 유형을 덤프한다(scripts/dump_absent_types.g 의 DumpAbsentTypesOfA).
# 목적: m = 5 의 유형 쪽 파이프라인을 B_n 쪽에서 따로 센 값(notes/extract_absent_types_output.txt 의 n=7, m=5 류 32개)과 견주는 것이다.
# mu 의 무늬는 네 가지뿐이다(지지집합이 F_2^5 를 생성하므로): 중복도 (1^7) 는 서로 다른 벡터 7개, (2,1^5) 는 6개, (3,1^4) 와 (2,2,1^3) 은 기저 5개.
# 모든 mu 는 켤레로 표준기저 e_1..e_5 를 지지집합에 담는다고 해도 된다. 그런 후보 496개를 GL(5,2) 켤레로 가른다.
# 손으로 센 값: (1^7) 8개, (2,1^5) 7개, (3,1^4) 1개, (2,2,1^3) 1개 = 17개. 아래에서 이 수가 나오는지 점검한다(안 나오면 Error).
# A_mu 는 중복도가 같은 벡터들의 집합을 차례로 집합째 고정해(부분군 역추적) 만든다. SampleAMu 의 Permuted 방식은 군이 작으면 궤도가 너무 커서 쓰지 않는다.
# 실행 (저장소 맨 위 폴더에서):
#   gap -q -o 4g scripts/run_m5_n7_mus.g < /dev/null > dump_n7.txt
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); Read("scripts/dump_absent_types.g");

# 중복도 목록 mu (길이 2^m, 점 번호 = 벡터 정수 + 1)로 정해지는 A_mu: 중복도가 같은 0 아닌 벡터들의 집합을 차례로 집합째 고정한다.
AmuByClasses := function(m, mu)
  local P, A, val, cls;
  P := GroupsOfM(m).P;
  A := P;
  for val in Set(mu{[2..2^m]}) do
    cls := Filtered([2..2^m], p -> mu[p] = val);
    if Length(cls) < 2^m - 1 then A := Stabilizer(A, cls, OnSets); fi;
  od;
  return A;
end;

# 두 중복도 목록이 P 의 원소로 옮겨지는가(중복도가 같은 벡터 집합을 차례로 옮긴다; 앞 단계에서 고른 원소의 모든 선택을 다음 단계의 군에서 찾는다).
EquivMu := function(P, mu1, mu2)
  local vals, G, h, val, c1, c2, g;
  if SortedList(mu1) <> SortedList(mu2) then return false; fi;
  G := P; h := ();
  for val in Set(mu1{[2..Length(mu1)]}) do
    c1 := OnSets(Filtered([2..Length(mu1)], p -> mu1[p] = val), h);
    c2 := Filtered([2..Length(mu2)], p -> mu2[p] = val);
    g := RepresentativeAction(G, c1, c2, OnSets);
    if g = fail then return false; fi;
    h := h * g;
    G := Stabilizer(G, c2, OnSets);
  od;
  return true;
end;

# 정수(벡터) 목록의 생성 차수(비트 벡터의 계수)
RankOfInts := function(m, ints)
  return RankMat(List(ints, v -> List(CoefficientsQadic(v, 2), x -> x * One(GF(2))){[1..1]} ));
end;
BitVec := function(m, v)
  local l;
  l := CoefficientsQadic(v, 2);
  while Length(l) < m do Add(l, 0); od;
  return l * One(GF(2));
end;
SpanRank := function(m, ints) return RankMat(List(ints, v -> BitVec(m, v))); end;

m := 5;
P5 := GroupsOfM(m).P;
basis := [1, 2, 4, 8, 16];
others := Filtered([1..31], v -> not v in basis);     # 표준기저가 아닌 0 아닌 벡터 26개
MuOf := function(multlist)      # [[v, 중복도], ...] -> 길이 32 목록
  local mu, pr;
  mu := ListWithIdenticalEntries(2^m, 0);
  for pr in multlist do mu[pr[1] + 1] := mu[pr[1] + 1] + pr[2]; od;
  return mu;
end;

cands := [];       # [무늬 이름, 중복도 목록 mu]
# (1^7): 기저 + 서로 다른 두 벡터
for e in Combinations(others, 2) do
  Add(cands, ["1^7", MuOf(Concatenation(List(basis, v -> [v, 1]), List(e, v -> [v, 1])))]);
od;
# (2,1^5): 기저 + 벡터 하나, 그 여섯 가운데 하나에 중복도 2
for w in others do
  for s in Concatenation(basis, [w]) do
    Add(cands, ["2,1^5", MuOf(Concatenation(List(basis, v -> [v, 1]), [[w, 1]], [[s, 1]]))]);
  od;
od;
# (3,1^4): 기저 + 그 가운데 하나에 2 를 더 얹음
for s in basis do
  Add(cands, ["3,1^4", MuOf(Concatenation(List(basis, v -> [v, 1]), [[s, 2]]))]);
od;
# (2,2,1^3): 기저 + 그 가운데 둘에 1 을 더 얹음
for pr in Combinations(basis, 2) do
  Add(cands, ["2,2,1^3", MuOf(Concatenation(List(basis, v -> [v, 1]), List(pr, v -> [v, 1])))]);
od;
Print("# 후보 ", Length(cands), "개 (손으로: 325 + 156 + 5 + 10 = 496)\n");
if Length(cands) <> 496 then Error("후보 수"); fi;

reps := [];
for c in cands do
  if not ForAny(reps, r -> r[1] = c[1] and EquivMu(P5, r[2], c[2])) then Add(reps, c); fi;
od;
Print("# GL(5,2) 켤레류: ", Length(reps), "개 (손으로 17개)\n");
for pat in ["1^7", "2,1^5", "3,1^4", "2,2,1^3"] do
  Print("#   무늬 ", pat, ": ", Number(reps, r -> r[1] = pat), "개\n");
od;
if Length(reps) <> 17 then Error("mu 류의 수가 17 이 아님"); fi;
if Number(reps, r -> r[1] = "1^7") <> 8 or Number(reps, r -> r[1] = "2,1^5") <> 7 then Error("무늬별 수"); fi;

ci := 0;
total := 0;
for r in reps do
  ci := ci + 1;
  mu := r[2];
  ints := Concatenation(List([1..31], v -> ListWithIdenticalEntries(mu[v + 1], v)));
  if Length(ints) <> 7 or SpanRank(m, Set(ints)) <> 5 then Error("mu 의 무게/차수"); fi;
  Print("# MU ", ci, " ", r[1], " ", ints, "\n");
  A := AmuByClasses(m, mu);
  nAbs := DumpAbsentTypesOfA(m, A, ci);
  if nAbs = fail then Error("A_mu 가 닫히지 않음: ", ci); fi;
  total := total + nAbs;
od;
Print("# 안 나타나는 유형 전체 ", total, "개 (B_n 쪽: 32개)\n");
QUIT;
