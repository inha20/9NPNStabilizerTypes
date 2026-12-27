# scripts/check_pair_census_m6.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (20): m = 6, A = GL(6,2)에서 닫힌 2-궤도 군 두 개의 교집합 K = J_a ∩ J_b^g 의 점검.
# 목록 L은 P4의 삼각형 탐색과 같은 8개이다: P2..P5(부분공간의 안정자군), W2 = GL(3,2) wr S_2, T = GL(3,2) (x) GL(2,2),
# Op = O^+(6,2), Om = O^-(6,2). 이 목록이 닫힌 2-궤도 군 전부라는 것은 증명하지 않았다(Liebeck의 계수 3 아핀군 분류에 기댄 [추측]).
# 쌍 (a, b)마다 J_a의 궤도(J_b의 GL-켤레들의 집합 위)를 모두 돌며 K = J_a ∩ J_b^g 를 만든다. T-T 쌍은 색인이 2천만이라 건너뛴다.
# K의 Omega(63점) 위 궤도 수 k가 3 이상 KMAX 이하인 K마다 다음을 구한다.
#   닫힘(모든 K-궤도를 집합으로 제자리에 두는 GL의 원소가 K뿐인가), 고정벡터 수, 닫혔고 고정벡터가 없으면
#   f(K) > 0 여부(K-궤도의 합집합 W 가운데 Stab_GL(W) = K 인 것이 있는가), f(K) = 0이면 |N_GL(K)/K|, 구별수 D,
#   최소 색 수 c(정확히 c'개 부류로 묶는 K-궤도(0 포함)의 분할 가운데 AGL(6,2) 안의 안정화군이 K인 것이 처음 나오는 c').
# 같은 결과를 내는 이중 잉여류는 한 줄로 묶고 개수를 적는다. 이 점검은 표본이며 K의 켤레류 전수가 아니다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 6g scripts/check_pair_census_m6.g < /dev/null   (약 4분)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
m := 6;
KMAX := 7;
GLm := GL(m, 2);
allv := Elements(F^m);
pos0 := Position(allv, Zero(F^m));
Om := Filtered(allv, v -> not IsZero(v));
posOf := v -> Position(Om, v);
P := Group(List(GeneratorsOfGroup(GLm), g -> Permutation(g, Om, OnRight)));
gensL := List(GeneratorsOfGroup(GLm), g -> Permutation(g, allv, OnRight));
gensT := List([1..m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
Gam := Group(Concatenation(gensL, gensT));
e := IdentityMat(m, F);
span := function(rows)
  return Set(List(Filtered(Elements(Subspace(F^m, rows)), v -> not IsZero(v)), posOf));
end;
O_P2 := span(e{[1,2]});  O_P3 := span(e{[1..3]});  O_P4 := span(e{[1..4]});  O_P5 := span(e{[1..5]});
O_W2 := Union(span(e{[1..3]}), span(e{[4..6]}));
Dlt := span(List([1..3], i -> e[i] + e[i+3]));
O_T := Union(O_W2, Dlt);
Qp := function(x) return x[1]*x[2] + x[3]*x[4] + x[5]*x[6]; end;
Qm := function(x) return x[1]*x[2] + x[3]*x[4] + x[5] + x[5]*x[6] + x[6]; end;
O_Op := Set(List(Filtered(Om, v -> IsZero(Qp(v))), posOf));
O_Om := Set(List(Filtered(Om, v -> IsZero(Qm(v))), posOf));
L := [ ["P2", O_P2], ["P3", O_P3], ["P4", O_P4], ["P5", O_P5], ["W2", O_W2], ["T", O_T], ["Op", O_Op], ["Om", O_Om] ];
J := List(L, x -> Stabilizer(P, x[2], OnSets));
Print("PCN 목록 (이름, 위수, 63점 위 궤도 길이): ", List([1..Length(L)], i -> [L[i][1], Size(J[i]), SortedList(List(Orbits(J[i], [1..63]), Length))]), "\n");

DistNumber := function(Q, k)
  local c, f, els;
  els := Filtered(Elements(Q), q -> not IsOne(q));
  for c in [1..k] do
    for f in Tuples([1..c], k) do
      if ForAll(els, q -> not ForAll([1..k], i -> f[i^q] = f[i])) then return c; fi;
    od;
  od;
  return fail;
end;

FindPartition := function(kx, c, test)
  local cur, found, rec_;
  cur := List([1..c], i -> []);  found := fail;
  rec_ := function(i, used)
    local j;
    if found <> fail then return; fi;
    if kx - i + 1 < c - used then return; fi;
    if i > kx then
      if used = c and test(cur) then found := List(cur, ShallowCopy); fi;
      return;
    fi;
    for j in [1..Minimum(used + 1, c)] do
      Add(cur[j], i);
      if j = used + 1 then rec_(i+1, used+1); else rec_(i+1, used); fi;
      Remove(cur[j]);
      if found <> fail then return; fi;
    od;
  end;
  rec_(1, 0);
  return found;
end;

HasGood := function(KP, orbK)
  local k, mask, W, i;
  k := Length(orbK);
  for mask in [0 .. 2^(k-1) - 1] do
    W := [];
    for i in [1..k-1] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbK[i]); fi; od;
    if Size(Stabilizer(P, Set(W), OnSets)) = Size(KP) then return true; fi;
  od;
  return false;
end;

MinColours := function(KP, orbK, D)
  local k, orbX, kx, test, c, i, found;
  k := Length(orbK);
  orbX := Concatenation([[pos0]], List(orbK, o -> List(o, j -> Position(allv, Om[j]))));
  kx := Length(orbX);
  test := function(Pt)
    local B, Sg;
    Sg := Gam;
    for B in Pt do
      Sg := Stabilizer(Sg, Set(Concatenation(orbX{B})), OnSets);
      if Size(Sg) = Size(KP) then return true; fi;
    od;
    return Size(Sg) = Size(KP);
  end;
  for i in [Maximum(D, 2) .. kx] do
    found := FindPartition(kx, i, test);
    if found <> fail then return i; fi;
  od;
  return fail;
end;

tab := [];  histo := [];  total := 0;
order := [1..Length(L)];  SortBy(order, i -> Size(J[i]));
for ia in [1..Length(order)] do
  for ib in [ia..Length(order)] do
    a := order[ia];  b := order[ib];
    if L[a][1] = "T" and L[b][1] = "T" then continue; fi;
    orb := Orbit(P, L[b][2], OnSets);
    dc := Orbits(J[a], orb, OnSets);
    for d in dc do
      total := total + 1;
      KP := Stabilizer(J[a], d[1], OnSets);
      orbK := List(Orbits(KP, [1..63]), Set);
      k := Length(orbK);
      if not IsBound(histo[k]) then histo[k] := 0; fi;
      histo[k] := histo[k] + 1;
      if k < 3 or k > KMAX then continue; fi;
      SortBy(orbK, o -> [Length(o), o[1]]);
      cl := P;
      for o in orbK do cl := Stabilizer(cl, o, OnSets); if Size(cl) = Size(KP) then break; fi; od;
      closed := (Size(cl) = Size(KP));
      fixed := Filtered([1..63], i -> ForAll(GeneratorsOfGroup(KP), g -> i^g = i));
      r := rec(a := L[a][1], b := L[b][1], order := Size(KP), k := k, orbs := List(orbK, Length), closed := closed, fix := Length(fixed), good := fail, nk := fail, D := fail, c := fail);
      if closed and Length(fixed) = 0 then
        r.good := HasGood(KP, orbK);
        if not r.good then
          N := Normalizer(P, KP);
          imgs := List(GeneratorsOfGroup(N), g -> PermList(List([1..k], i -> First([1..k], j -> orbK[i][1]^g in orbK[j]))));
          r.nk := Size(N) / Size(KP);
          r.D := DistNumber(Group(imgs, ()), k);
          r.c := MinColours(KP, orbK, r.D);
        fi;
      fi;
      Add(tab, r);
    od;
  od;
od;

Print("PCN 이중 잉여류 ", total, "개; K의 궤도 수 분포(궤도 수, 개수): ", List(Filtered([1..Length(histo)], i -> IsBound(histo[i])), i -> [i, histo[i]]), "\n");
for kk in [3..KMAX] do
  s := Filtered(tab, r -> r.k = kk);
  Print("PCN k=", kk, ": 이중 잉여류 ", Length(s), "개; 닫힘 ", Number(s, r -> r.closed),
        "; 닫힘이고 고정벡터 0 ", Number(s, r -> r.closed and r.fix = 0),
        "; 그 가운데 f>0 ", Number(s, r -> r.good = true), ", f=0 ", Number(s, r -> r.good = false), "\n");
od;
zero := Filtered(tab, r -> r.good = false);
keys := Set(List(zero, r -> [r.k, r.order, r.orbs, r.a, r.b, r.nk, r.D, r.c]));
Print("PCN f=0인 닫힌 K(고정벡터 0): 서로 다른 (k, |K|, 궤도, 쌍, |N/K|, D, c) ", Length(keys), "가지\n");
for x in keys do
  Print("PCN f=0 k=", x[1], " |K|=", x[2], " 궤도=", x[3], " 쌍=(", x[4], ",", x[5], ") |N_A(K)/K|=", x[6], " D=", x[7], " c=", x[8], " c-D=", x[8] - x[7],
        " [이중 잉여류 ", Number(zero, r -> [r.k, r.order, r.orbs, r.a, r.b, r.nk, r.D, r.c] = x), "개]\n");
od;
Print("PCN f=0인 K의 (k, D) 분포: ", Collected(List(zero, r -> [r.k, r.D])), "\n");
Print("PCN D=1이고 f=0인 K: ", Filtered(keys, x -> x[7] = 1), "\n");
QUIT_GAP(0);
