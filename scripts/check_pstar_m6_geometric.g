# scripts/check_pstar_m6_geometric.g (Claude가 쓴 코드이고 저자 검토 전이다)
# m = 6 에서 기하적인 닫힌 군 A1 몇 개와 그 닫힌 부분군 H 전부에 대해 명제 P*(scripts/check_pstar_general.g 참조)를 점검한다.
# A1 은 PG(5,2) 의 점 집합의 GL(6,2) 안정화군이다(그러므로 닫혔다).
#   Qplus: 쌍곡 이차형식 x1 x2 + x3 x4 + x5 x6 의 특이점 35개 (안정화군 O+(6,2) = S_8, 위수 40,320)
#   Qminus: 타원 이차형식 x1 x2 + x3 x4 + x5^2 + x5 x6 + x6^2 의 특이점 27개 (O-(6,2), 위수 51,840)
#   S7: 짝수 무게 가군 E (F_2^7 의 무게가 짝수인 벡터, 차원 6)의 무게 6인 벡터 7개 (S_7, 위수 5,040)
#   PL: 서로 만나지 않는 평면 둘의 합집합 14점 (GL(3,2) wr 2, 위수 56,448)
#   LLL: 둘씩 만나지 않는 직선 셋의 합집합 9점 (GL(2,2) wr S_3, 위수 1,296)
#   PLine: 서로 만나지 않는 평면과 직선의 합집합 10점
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'A1CAP := 60000; Read("scripts/check_pstar_m6_geometric.g");' < /dev/null
# 한계: 이 몇 개의 A1 에서 나오는 닫힌 군만 본다(m = 6 의 닫힌 군 전부가 아니다).
MM := 6;
SKIPSET := true;
if not IsBound(A1CAP) then A1CAP := 60000; fi;
EXTRA_FUNC := function(GG)
  local P, vs, Zr, Qp, Qm, mk, res, pi1, pi2, l1, l2, l3, T7, w, v, j;
  P := GG.P; vs := GG.vs; Zr := Zero(GF(2));
  Qp := function(x) return x[1]*x[2] + x[3]*x[4] + x[5]*x[6]; end;
  Qm := function(x) return x[1]*x[2] + x[3]*x[4] + x[5]^2 + x[5]*x[6] + x[6]^2; end;
  mk := function(T) return Stabilizer(P, Set(T), OnSets); end;
  res := [];
  Add(res, ["Qplus", mk(Filtered([2..64], p -> Qp(vs[p]) = Zr))]);
  Add(res, ["Qminus", mk(Filtered([2..64], p -> Qm(vs[p]) = Zr))]);
  # 점 번호 = 벡터 정수 + 1; 벡터 정수의 비트 j-1 이 j 번째 성분
  pi1 := Filtered([2..64], p -> (p - 1) < 8);
  pi2 := Filtered([2..64], p -> ((p - 1) mod 8) = 0);
  l1 := Filtered([2..64], p -> (p - 1) in [1, 2, 3]);
  l2 := Filtered([2..64], p -> (p - 1) in [4, 8, 12]);
  l3 := Filtered([2..64], p -> (p - 1) in [16, 32, 48]);
  Add(res, ["PL", mk(Union(pi1, pi2))]);
  Add(res, ["LLL", mk(Union(l1, l2, l3))]);
  Add(res, ["PLine", mk(Union(pi1, Filtered([2..64], p -> (p - 1) in [8, 16, 24])))]);
  T7 := [];
  Add(T7, 63 + 1);
  for j in [1..6] do Add(T7, 63 - 2^(j-1) + 1); od;
  Add(res, ["S7", mk(T7)]);
  return res;
end;
Read("scripts/check_pstar_general.g");
