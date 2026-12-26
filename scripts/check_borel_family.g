# 정리 B(보렐 족)의 점검. 3절 (파)의 정리 B를 GAP의 군 연산으로 정의대로 확인한다.
# 설정: V = GF(2)^n(열벡터), B = 상삼각 단위행렬군(U_n(2)), B를 품는 모든 A(= 포물선 부분군 P_J,
#   J는 {1,...,n-1}의 부분집합, P_J = <B, s_i : i in J>), Gamma = V x| A, K = B.
# 점검 내용(A마다):
#   (1) K-궤도가 o_0 = {0}, o_i = e_i + F_{i-1}(i = 1..n)인지, K가 Gamma에서 닫혔는지,
#   (2) N_Gamma(K)가 K와 평행이동 tau(e_1만큼)로 생긴 위수 2|K|인 군인지,
#   (3) 궤도 인덱스 집합 {0,...,n}의 모든 집합 분할(각 블록이 한 색)에 대해 안정화군을
#       GAP의 Stabilizer(Gamma, 블록의 합집합 튜플, OnTuplesSets)로 구하고 정리 B의 식
#       Stab = tau^eps (P_J(chi) cap A) tau^(-eps)와 군으로서 같은지,
#   (4) 안정화군이 K인 분할의 최소 블록 수 c가 s_1 in A이면 3, 아니면 2인지.
# 사용: 저장소 맨 위 폴더에서
#   gap -q -o 3g -c 'NMIN := 2; NMAX := 4; Read("scripts/check_borel_family.g");' < /dev/null
# 변수: NMIN, NMAX(n의 범위), ONLYJ(n = NMAX일 때만 쓸 J의 목록; 기본은 모든 J).
# Claude가 쓴 코드이고 저자 검토 전이다.

SizeScreen([1000, 24]);
if not IsBound(NMIN) then NMIN := 2; fi;
if not IsBound(NMAX) then NMAX := 4; fi;
if not IsBound(ONLYJ) then ONLYJ := fail; fi;

BoolInt := function(b) if b then return 1; else return 0; fi; end;

BorelCheck := function(n, onlyJ)
  local pts, PosV, Lev, MatPerm, Elem, Sw, Tr, Bgens, B, GLn, tau, Js, J, PJ, A, Gam, orbs, orbsK,
        ok, closedK, Nrm, parts, P, blocks, classes, stab, sameb, color, eps, cc, JJ, expected, SJ,
        nMis, nCheck, cval, s1inA, Aorbs, Acl, t0, ordA, nTrivial, cexp;
  pts := Tuples([0, 1], n);
  PosV := function(v) return Position(pts, v); end;
  Lev := function(v) local i; for i in [n, n-1 .. 1] do if v[i] = 1 then return i; fi; od; return 0; end;
  MatPerm := function(M)
    return PermList(List(pts, v -> PosV(List([1..n], i -> (M[i]*v) mod 2))));
  end;
  Elem := function(i, j)  # I + E_{i,j}: e_j -> e_j + e_i (i < j)
    local M; M := IdentityMat(n); M[i][j] := 1; return M;
  end;
  Sw := function(i)  # i 와 i+1 을 맞바꾸는 순열행렬
    local M; M := IdentityMat(n); M[i][i] := 0; M[i+1][i+1] := 0; M[i][i+1] := 1; M[i+1][i] := 1; return M;
  end;
  Bgens := Concatenation(List([1..n-1], i -> List([i+1..n], j -> MatPerm(Elem(i, j)))));
  B := Group(Bgens);
  GLn := Group(Concatenation(Bgens, List([1..n-1], i -> MatPerm(Sw(i)))));
  Tr := function(i)  # e_i 만큼의 평행이동
    return PermList(List(pts, v -> PosV(List([1..n], l -> (v[l] + BoolInt(l = i)) mod 2))));
  end;
  tau := Tr(1);
  orbs := List([0..n], l -> Filtered([1..2^n], p -> Lev(pts[p]) = l));
  Js := Combinations([1..n-1]);
  if onlyJ <> fail then Js := onlyJ; fi;
  for J in Js do
    t0 := Runtime();
    PJ := Group(Concatenation(Bgens, List(J, i -> MatPerm(Sw(i)))));
    A := PJ;
    ordA := Size(A);
    Gam := Group(Concatenation(GeneratorsOfGroup(A), List([1..n], i -> Tr(i))));
    # (1) K-궤도와 닫힘
    orbsK := Set(List(Orbits(B, [1..2^n]), Set));
    ok := (orbsK = Set(List(orbs, Set)));
    closedK := (Stabilizer(Gam, orbs, OnTuplesSets) = B);
    # (2) 정규화군
    Nrm := Normalizer(Gam, B);
    # A가 닫혔는지(비영벡터 위의 A-궤도를 모두 제자리에 두는 GL(n,2)의 원소 전체가 A인지)
    Aorbs := List(Orbits(A, Filtered([1..2^n], p -> Lev(pts[p]) > 0)), Set);
    Acl := Stabilizer(GLn, Aorbs, OnTuplesSets);
    s1inA := (n >= 2) and (MatPerm(Sw(1)) in A);
    if s1inA then cexp := 3; else cexp := 2; fi;
    # (3), (4)
    parts := PartitionsSet([0..n]);
    nMis := 0; nCheck := 0; cval := infinity; nTrivial := 0;
    for P in parts do
      blocks := P;
      classes := List(blocks, b -> Union(List(b, i -> orbs[i+1])));
      stab := Stabilizer(Gam, classes, OnTuplesSets);
      sameb := ForAny(blocks, b -> 0 in b and 1 in b);
      if sameb then
        # chi(o_0) = chi(o_1)이면 tau가 색칠을 보존하므로 안정화군이 K보다 크다
        nCheck := nCheck + 1;
        if not (tau in stab and Size(stab) > Size(B)) then nMis := nMis + 1; fi;
      else
        color := function(i) return PositionProperty(blocks, b -> i in b); end;
        eps := 0; if ForAny(blocks, b -> 0 in b and 2 in b) then eps := 1; fi;
        # 정리 B의 c_i: eps = 1이면 c_1 = chi(o_0), 그 밖에는 chi(o_i)
        cc := List([1..n], i -> color(i));
        if eps = 1 then cc[1] := color(0); fi;
        JJ := Filtered([1..n-1], i -> cc[i] = cc[i+1]);
        SJ := Group(Concatenation(Bgens, List(JJ, i -> MatPerm(Sw(i)))));
        expected := ConjugateGroup(Intersection(SJ, A), tau^eps);
        nCheck := nCheck + 1;
        if stab <> expected then nMis := nMis + 1; fi;
        if stab = B then cval := Minimum(cval, Length(blocks)); nTrivial := nTrivial + 1; fi;
      fi;
    od;
    Print("n=", n, " J=", J, " |A|=", ordA, " s1가 A에 듦=", s1inA, " A 닫힘=", Size(Acl) = ordA,
          " |K|=", Size(B), " k=", Length(orbs), " 궤도=", List(orbs, Length),
          " 궤도 일치=", ok, " K 닫힘=", closedK, " |N:K|=", Size(Nrm)/Size(B),
          " N=<K,tau>=", Nrm = ClosureGroup(B, tau),
          " 집합 분할 ", nCheck, "개 중 식 불일치 ", nMis,
          " c=", cval, " (기대 ", cexp, ") 시간 ", QuoInt(Runtime() - t0, 1000), "초\n");
  od;
end;

for n_ in [NMIN..NMAX] do
  if n_ = NMAX then BorelCheck(n_, ONLYJ); else BorelCheck(n_, fail); fi;
od;
