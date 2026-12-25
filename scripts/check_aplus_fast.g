# check_aplus_fast.g
# ==================
# scripts/aplus_fast.g (곱 구조로 A0 (+) I_r 의 K 류와 안 나타나는 유형을 구하는 방법)을 m <= 4 의 전체 분류로 점검한다.
#   닫힌 A 에 대해 'A 가 r 차원 이상의 자명한 직합 인자를 가진다' <=> A = A0 (+) I_r (A0 <= GL(m-r,2) 도 닫힘) 이다(노트 3절).
#   목표 m (3, 4)와 r (1..m-1)마다:
#     (a) 곱 구조: 닫힌 A0 <= GL(m-r,2) 의 류 대표마다 A0 (+) I_r 의 안 나타나는 유형의 모양 키 [|A|, A 의 궤도 크기, |K|, k, K 의 궤도 크기, |N_Gamma(K)|] 를 모은다(GL(m,2)에서 켤레인 A 는 한 번만).
#     (b) 기준: typedata_m4.g (전체 분류 704개)에서 A 의 자명한 직합 인자의 차원이 r 이상인 유형의 같은 키.
#   두 다중집합이 같아야 한다. 그리고 (c) r = 1 이면 일반 방법(scripts/analyze_two_group_absent.g 의 KListOfA)으로 같은 A 의 K 류 수와 닫힌 K 수를 구해 견준다.
# 입력: typedata_m4.g (python3 -I scripts/dump_to_gap_data.py --dump notes/dump_absent_types_output.txt.gz --parts notes/compare_c_distinguishing_parts.jsonl.gz --out typedata_m4.g 로 만든다).
# 실행 (저장소 맨 위 폴더에서): gap -q -o 3g scripts/check_aplus_fast.g < /dev/null > check_aplus_fast_output.txt
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

Read("scripts/type_driven_absent.g"); Read("scripts/analyze_two_group_absent.g"); Read("scripts/dump_absent_types.g"); Read("scripts/aplus_fast.g");
Read("typedata_m4.g");

# 점 p <-> 정수 p-1 (비트 i <-> 좌표 i)에서 순열 a 의 행렬(행 i = 기저벡터 e_i 의 상, 행벡터에 오른쪽에서 곱한다).
MatOfPerm := function(a, m)
  local rows, i, v, l;
  rows := [];
  for i in [1..m] do
    v := (2^(i-1) + 1)^a - 1;
    l := CoefficientsQadic(v, 2);
    while Length(l) < m do Add(l, 0); od;
    Add(rows, l * One(GF(2)));
  od;
  return rows;
end;

# A 의 자명한 직합 인자의 최대 차원 = (A 의 고정벡터) x (A 의 불변 범함수) 짝짓기 행렬의 계수.
TrivSummandDim := function(A, m)
  local I, mats, X, Y, fix, inv, B;
  if Size(A) = 1 then return m; fi;
  I := IdentityMat(m, GF(2));
  mats := List(GeneratorsOfGroup(A), a -> MatOfPerm(a, m));
  X := List([1..m], i -> Concatenation(List(mats, M -> (M - I)[i])));
  fix := NullspaceMat(X);                                   # v M = v
  Y := List([1..m], i -> Concatenation(List(mats, M -> TransposedMat(M - I)[i])));
  inv := NullspaceMat(Y);                                   # M f = f
  if Length(fix) = 0 or Length(inv) = 0 then return 0; fi;
  B := List(fix, e -> List(inv, f -> e * f));
  return RankMat(B);
end;

When := function(cond, a, b) if cond then return a; else return b; fi; end;
ShapeKey := function(Asz, sizesA, Ksz, korb, Nsz) return [Asz, sizesA, Ksz, Length(korb), korb, Nsz]; end;

allOk := true;
for m in [3, 4] do
  # 기준: 전체 분류에서 모양 키와 자명한 직합 인자의 차원을 구한다.
  refs := [];
  for t in TYPEDATA do
    if t.m <> m then continue; fi;
    Gam := Group(List(t.gg, PermList));
    A := Stabilizer(Gam, 1);
    K := Group(List(t.kg, PermList), ());
    orbsA := Orbits(A, [2..2^m]);
    korb := SortedList(List(Orbits(K, [1..2^m]), Length));
    Add(refs, rec(td := TrivSummandDim(A, m), key := ShapeKey(Size(A), SortedList(List(orbsA, Length)), Size(K), korb, Size(Normalizer(Gam, K)))));
  od;
  Print("# m=", m, ": 전체 분류의 유형 ", Length(refs), "개, 자명한 직합 인자 차원별 개수 ",
        List([0..m], d -> Number(refs, x -> x.td = d)), "\n");
  for r in [1..m-1] do
    m0 := m - r;
    P0 := GroupsOfM(m0).P; V0 := GroupsOfM(m0).V; P := GroupsOfM(m).P;
    seenA := []; fastKeys := []; nA := 0; cmpOk := true;
    for c in ConjugacyClassesSubgroups(P0) do
      A0 := Representative(c);
      orbs0 := List(Orbits(A0, [2..2^m0]), Set);
      S := P0; for O in orbs0 do S := Stabilizer(S, O, OnSets); od;
      if Size(S) <> Size(A0) then continue; fi;               # A0 가 닫히지 않음
      Gamma0 := ClosureGroup(V0, A0);
      res := AbsentTypesOfAplus(m0, r, Gamma0, V0, A0);
      if not res.closed then Error("A0 가 닫혔는데 A0 (+) I_r 이 닫히지 않음"); fi;
      if ForAny(seenA, B -> Size(B) = Size(res.A) and IsConjugate(P, B, res.A)) then continue; fi;
      Add(seenA, res.A); nA := nA + 1;
      for ty in res.types do Add(fastKeys, ShapeKey(Size(res.A), res.sizesA, ty.Ksz, ty.korb, ty.Nsz)); od;
      if r = 1 then
        # (c) 일반 방법의 K 류 수와 닫힌 K 수
        Ks2 := KListOfA(2^m, res.Gamma, GroupsOfM(m).V, res.A);
        nCl2 := Number(Ks2, K -> ClosedInGroup(res.Gamma, K, OrbSets(K, 2^m)));
        if Length(Ks2) <> res.nK or nCl2 <> res.nClosed then
          cmpOk := false;
          Print("  K 류 수가 다름: |A|=", Size(res.A), " 곱 구조 ", res.nK, "/", res.nClosed, " 일반 ", Length(Ks2), "/", nCl2, "\n");
        fi;
      fi;
    od;
    refKeys := List(Filtered(refs, x -> x.td >= r), x -> x.key);
    Sort(fastKeys); Sort(refKeys);
    same := (fastKeys = refKeys);
    if not same then allOk := false; fi;
    if r = 1 and not cmpOk then allOk := false; fi;
    Print("m=", m, " r=", r, " (m0=", m0, "): 닫힌 A0 로 만든 서로 다른 A ", nA, "개, 곱 구조의 안 나타나는 유형 ", Length(fastKeys),
          "개, 전체 분류에서 자명한 직합 인자 차원 >= ", r, " 인 유형 ", Length(refKeys), "개 -> ", When(same, "같음", "다름"),
          When(r = 1, Concatenation(", 일반 방법과 K 류 수·닫힌 K 수 ", When(cmpOk, "같음", "다름")), ""), "\n");
    if not same then
      Print("  곱 구조에만: ", Filtered(Set(fastKeys), k -> Number(fastKeys, x -> x = k) <> Number(refKeys, x -> x = k)), "\n");
    fi;
  od;
od;
Print(When(allOk, "전체 결과: 모두 같음\n", "전체 결과: 다른 곳이 있음\n"));
QUIT;
