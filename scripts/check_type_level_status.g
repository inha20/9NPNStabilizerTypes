# check_type_level_status.g
# =========================
# 변수를 모두 쓰는 닫힌 군 H <= B_n (n = 2..6 전부, n = 7 은 안 나타나는 류)의 상태를, B_n 이 아니라 유형 (A_mu, K) 만 보고 다시 가린다.
# 노트 `2026-11-12_stabilizer_types.md` 3절 "일반 n (5)"의 정리 E(닫힘과 나타남은 (A_mu, K) 에만 의존한다)의 점검이다.
#
# 입력: scripts/export_type_data.py 가 만든 파일(TYPEDATA = [[n, j, 상태, m, 열, K 생성원], ...]).
# 한 류마다
#   mu(v) = (열 중에 v 가 몇 번 나오나),  A_mu = GL(m,2) 에서 mu 를 보존하는 변환 전체(수준집합마다 Stabilizer),
#   Gamma = V x| A_mu (V = F_2^m 의 평행이동군),  K = 주어진 생성원이 만드는 군(= H 가 F_2^m 에 하는 아핀 작용의 상)
# 을 만들고 다음을 점검한다.
#   (1) K <= Gamma 이고 K ∩ V = 1,
#   (2) 닫힘: Stab_Gamma(K-궤도마다 다른 값) = K,
#   (3) 나타남: K-불변인 2-색칠 가운데 Stab_Gamma 가 K 인 것이 있다 (CoverAbsent 의 반대. CHECK_SLOW 이면 k <= 12 에서 정의 그대로(AppearsPair)도 점검),
#   (4) 표의 상태(present/absent)와 같은가: 상태 present <=> 닫혔고 나타남, absent <=> 닫혔고 안 나타남.
# 어긋나는 류가 있으면 그 줄을 내고, 끝에 (n, m, 상태)별 개수와 어긋남 수를 낸다.
#
# 실행: gap -A -q -o 4g 로 열고
#   TYPEDATA_FILE := "작업폴더/typedata.g"; CHECK_SLOW := true; Read("scripts/check_type_level_status.g");
#   (m = 6 이 있어 GL(6,2) 를 만든다. n <= 6 전체가 수 분)
#
# 2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.

Read("scripts/type_driven_absent.g");
Read(TYPEDATA_FILE);

if not IsBound(CHECK_SLOW) then CHECK_SLOW := false; fi;

CACHE := rec();

GetM := function(m)
  local n2, vs, hom, P, trs, V, key;
  key := String(m);
  if IsBound(CACHE.(key)) then return CACHE.(key); fi;
  n2 := 2^m;
  vs := List([0..n2-1], v -> vecOf(m, v));
  hom := ActionHomomorphism(GL(m, 2), vs, OnRight);
  P := Image(hom);
  trs := List(IdentityMat(m, GF(2)), e -> Permutation(e, vs, function(v, w) return v + w; end));
  V := Group(trs);
  CACHE.(key) := rec(n2 := n2, P := P, V := V);
  return CACHE.(key);
end;

CheckOne := function(rec1)
  local n, j, status, m, cols, perms, G, n2, P, V, val, S, x, lev, Gam, K, orbsK, closed, appears, inV, res, c, p, kperm;
  n := rec1[1]; j := rec1[2]; status := rec1[3]; m := rec1[4]; cols := rec1[5]; perms := rec1[6];
  G := GetM(m);
  n2 := G.n2; P := G.P; V := G.V;
  val := List([1..n2], p -> 0);
  for c in cols do val[c + 1] := val[c + 1] + 1; od;
  S := P;
  for x in Set(val{[2..n2]}) do
    lev := Filtered([2..n2], p -> val[p] = x);
    S := Stabilizer(S, lev, OnSets);
  od;
  Gam := ClosureGroup(V, S);
  K := Group(Concatenation(List(perms, PermList), [()]));
  res := rec(n := n, j := j, m := m, status := status, ok := true, why := "");
  if not IsSubgroup(Gam, K) then res.ok := false; res.why := "K 가 Gamma 에 들지 않음"; return res; fi;
  if Size(Intersection(K, V)) <> 1 then res.ok := false; res.why := "K 가 평행이동을 품음"; return res; fi;
  orbsK := OrbSets(K, n2);
  closed := ClosedInGroup(Gam, K, orbsK);
  if not closed then res.ok := false; res.why := "닫히지 않음(표에서는 닫힘)"; return res; fi;
  appears := CoverAbsent(Gam, K, orbsK, n2);
  if appears = fail then res.ok := false; res.why := "CoverAbsent 가 미정(fail)"; return res; fi;
  appears := not appears;
  if CHECK_SLOW and Length(orbsK) <= 12 then
    if appears <> AppearsPair(Gam, K, orbsK) then res.ok := false; res.why := "CoverAbsent 와 AppearsPair 가 다름"; return res; fi;
  fi;
  if (status = "present") <> appears then res.ok := false; res.why := Concatenation("상태 어긋남: 표 ", status, ", 유형 판정 나타남=", String(appears)); fi;
  res.k := Length(orbsK); res.sizeA := Size(S); res.sizeK := Size(K);
  return res;
end;

counts := rec();
bad := 0;
total := 0;
for r in TYPEDATA do
  res := CheckOne(r);
  total := total + 1;
  key := Concatenation("n=", String(res.n), " m=", String(res.m), " ", res.status);
  if not IsBound(counts.(key)) then counts.(key) := 0; fi;
  counts.(key) := counts.(key) + 1;
  if not res.ok then
    bad := bad + 1;
    Print("어긋남: n=", res.n, " j=", res.j, " m=", res.m, " 상태=", res.status, " : ", res.why, "\n");
  fi;
od;
Print("점검한 류 ", total, "개, 어긋남 ", bad, "개\n");
for key in Set(RecNames(counts)) do Print("  ", key, ": ", counts.(key), "\n"); od;
