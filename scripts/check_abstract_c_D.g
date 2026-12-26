# scripts/check_abstract_c_D.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 순열군 일반에서 c(Γ,K) 와 D(Ñ) 를 정의대로 구해 c <= D+1 을 시험한다(Γ 는 S_n 의 부분군 류 전부, K 는 Γ 에서 닫힌 부분군 류).
# c: K-궤도의 집합 분할 가운데 각 블록을 따로 보존하는 Γ 의 원소 전체가 K 인 것의 최소 블록 수. D: Ñ 의 구별수(블록마다 보존하는 Ñ 의 원소가 자명한 분할의 최소 블록 수).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'NMIN := 4; NMAX := 7; Read("scripts/check_abstract_c_D.g");' < /dev/null   (n = 8 은 오래 걸려 돌리지 않았다)
# 쌍 (Γ, K): Γ 는 S_n 의 부분군 켤레류(자명군 제외), K < Γ 는 Γ 에서 닫힌 부분군 켤레류. 아핀 구조(V 가 정칙 정규 초등 가환 2-군, K ∩ V = 1)는 요구하지 않는다. c 는 K-궤도의 분할 가운데 블록을 따로 보존하는 Γ 의 원소가 K 뿐인 것의 최소 블록 수(블록 6개까지만 찾는다), D 는 N_Γ(K)/K 의 구별수(8까지).
# 출력: n 마다 한 줄. "c-D 분포"는 (c - D, 쌍의 수) 목록, "D=1 인 안 나타남"은 안 나타남(c >= 3)이면서 D = 1 인 쌍의 (|Γ|, |K|, K-궤도 수, c), "c>D+1 위반"은 (|Γ|, |K|, 궤도 수, 궤도 크기, c, D)이고 c 나 D 를 한도 안에서 못 구한 쌍은 "?" 로 적는다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(NMIN) then NMIN := 4; fi;
if not IsBound(NMAX) then NMAX := 7; fi;
# k 개 원소의 집합 분할(제한 성장 문자열), 블록 수 nb 이하
RGPartitions := function(k, maxb)
  local res, rec1;
  res := [];
  rec1 := function(i, cur, nb)
    local b;
    if i > k then Add(res, ShallowCopy(cur)); return; fi;
    for b in [1..Minimum(nb + 1, maxb)] do
      cur[i] := b;
      rec1(i + 1, cur, Maximum(nb, b));
    od;
    Unbind(cur[i]);
  end;
  rec1(1, [], 0);
  return res;
end;
StabOfPartition := function(G, orbs, part, goal)
  local H, b, idx, nbk;
  H := G;
  nbk := Maximum(part);
  for b in [1..nbk] do
    idx := Filtered([1..Length(part)], j -> part[j] = b);
    H := Stabilizer(H, Union(orbs{idx}), OnSets);
    if Size(H) = goal then return H; fi;
  od;
  return H;
end;
FindC := function(G, K, orbs, maxc)
  local k, nb, P, p;
  k := Length(orbs);
  for nb in [1..Minimum(maxc, k)] do
    for p in RGPartitions(k, nb) do
      if Maximum(p) = nb and Size(StabOfPartition(G, orbs, p, Size(K))) = Size(K) then return nb; fi;
    od;
  od;
  return fail;
end;
FindD := function(Nt, k, maxd)
  local nb, p, H, b, idx;
  for nb in [1..Minimum(maxd, k)] do
    for p in RGPartitions(k, nb) do
      if Maximum(p) = nb then
        H := Nt;
        for b in [1..nb] do
          idx := Filtered([1..k], j -> p[j] = b);
          H := Stabilizer(H, idx, OnSets);
          if Size(H) = 1 then break; fi;
        od;
        if Size(H) = 1 then return nb; fi;
      fi;
    od;
  od;
  return fail;
end;
for n in [NMIN..NMAX] do
  t0 := Runtime();
  nPairs := 0; nPresent := 0; nAbsent := 0; viol := []; dOne := []; diffs := []; skipped := 0;
  for cG in ConjugacyClassesSubgroups(SymmetricGroup(n)) do
    G := Representative(cG);
    if Size(G) = 1 then continue; fi;
    for cK in ConjugacyClassesSubgroups(G) do
      K := Representative(cK);
      if Size(K) = Size(G) then continue; fi;
      orbs := List(Orbits(K, [1..n]), Set);
      cl := G;
      for B in orbs do cl := Stabilizer(cl, B, OnSets); if Size(cl) = Size(K) then break; fi; od;
      if Size(cl) <> Size(K) then continue; fi;
      nPairs := nPairs + 1;
      k := Length(orbs);
      if k > 9 then skipped := skipped + 1; continue; fi;
      c := FindC(G, K, orbs, 2);
      if c <> fail then nPresent := nPresent + 1; continue; fi;
      nAbsent := nAbsent + 1;
      c := FindC(G, K, orbs, 6);
      N := Normalizer(G, K);
      Nt := Image(ActionHomomorphism(N, orbs, OnSets));
      D := FindD(Nt, k, 8);
      if c = fail or D = fail then Add(viol, ["?", Size(G), Size(K), k, c, D]); continue; fi;
      Add(diffs, c - D);
      if D = 1 then Add(dOne, [Size(G), Size(K), k, c]); fi;
      if c > D + 1 then Add(viol, [Size(G), Size(K), k, List(orbs, Length), c, D]); fi;
    od;
  od;
  Print("n=", n, ": 닫힌 (Γ,K) 쌍(K<Γ) ", nPairs, " (k>9 생략 ", skipped, "); 나타남(c<=2) ", nPresent, "; 안 나타남 ", nAbsent,
        "; c-D 분포 ", Collected(diffs), "; D=1 인 안 나타남 ", Length(dOne), " ", dOne{[1..Minimum(4, Length(dOne))]},
        "; c>D+1 위반 ", Length(viol), " 예 ", viol{[1..Minimum(4, Length(viol))]}, "; 시간 ", Int((Runtime() - t0) / 1000), "초\n");
od;
QUIT;
