# scripts/check_merge_graph_bound.g
# 노트 3절 "일반 n (7)" (파)의 명제 Q(c): c >= max(D, χ(M)) 을 유형마다 점검하고, 비 N-변 그래프 M' 의 채색수를 센다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. M 은 K-궤도 𝒪 위의 쌍 병합 그래프이다: 두 궤도 a, b 만 합치고 나머지는 그대로 둔 분할의 닫힌 군
#   M(a,b) = {Γ 의 원소 가운데 o_a ∪ o_b 와 다른 궤도를 각각 제자리에 두는 것} 이 K 보다 크면 {a, b} 가 변이다.
#   명제 Q(c): K 를 안정화군으로 갖는 색칠은 M 의 진짜 채색이므로 c >= χ(M) 이고, 정칙 색칠이어야 하므로 c >= D 이다.
#   M' 은 M(a,b) ∩ N = K 인 변(정규화군 N = N_Γ(K) 밖의 원소로만 이루어진 변)만 모은 그래프이다.
#   M(a,b) ∩ N 의 K 밖의 원소는 Ñ 의 호환 (a b) 로 작용하므로 그 변은 정칙 색칠이 저절로 푼다.
# 출력 줄: G i m k D c |E| chiM omega c-max(D,chiM) |E'| chiP
#   (|E| = M 의 변의 수, chiM = χ(M), omega = M 의 최대 클릭, |E'| = M' 의 변의 수, chiP = χ(M'))
# 마지막에 요약: c = max(D, chiM) 인 유형, c < max 인 유형(나와서는 안 된다), c > max 인 유형, chiM > D 인 유형, chiP > 2 인 유형과 chiP 의 최댓값.
#
# 사용 (저장소 맨 위 폴더에서; 입력 typedata_*.g 는 scripts/dump_to_gap_data.py 로 만든다):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_merge_graph_bound.g");' < /dev/null
#   선택: FROM := a; TO := b;
# 한계: 채색수와 최대 클릭은 가지치기 역추적으로 정확히 구한다. 안정화군, 정규화군은 GAP 의 Stabilizer, Normalizer 에 기댄다.

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(DATAFILE) then Error("DATAFILE"); fi;
Read(DATAFILE);
if not IsBound(FROM) then FROM := 0; fi;
if not IsBound(TO) then TO := Length(TYPEDATA) - 1; fi;

StabOfColoring := function(G, orbs, chi, ksz)
  local H, c, idx;
  H := G;
  for c in Set(chi) do
    idx := Filtered([1..Length(chi)], j -> chi[j] = c);
    H := Stabilizer(H, Set(Union(orbs{idx})), OnSets);
    if Size(H) = ksz then return H; fi;
  od;
  return H;
end;

# 정점 0..k-1, 인접 목록 adj. 채색수(정확): 가지치기 역추적
ChromaticNumber := function(k, adj)
  local best, col, order, rec1, deg, tryk, canColor;
  if k = 0 then return 0; fi;
  deg := List([1..k], v -> Length(adj[v]));
  order := List([1..k], v -> v);
  SortBy(order, v -> -deg[v]);
  canColor := function(t)
    local colr, go;
    colr := List([1..k], v -> 0);
    go := function(idx, used)
      local v, c, ok, w;
      if idx > k then return true; fi;
      v := order[idx];
      for c in [1..Minimum(used + 1, t)] do
        ok := true;
        for w in adj[v] do
          if colr[w] = c then ok := false; break; fi;
        od;
        if ok then
          colr[v] := c;
          if go(idx + 1, Maximum(used, c)) then return true; fi;
          colr[v] := 0;
        fi;
      od;
      return false;
    end;
    return go(1, 0);
  end;
  tryk := 1;
  while not canColor(tryk) do tryk := tryk + 1; od;
  return tryk;
end;

MaxClique := function(k, adj)
  local best, go;
  best := 0;
  go := function(cand, size)
    local v, newc;
    if size > best then best := size; fi;
    if size + Length(cand) <= best then return; fi;
    while Length(cand) > 0 do
      if size + Length(cand) <= best then return; fi;
      v := cand[1];
      newc := Filtered(cand, w -> w <> v and w in adj[v]);
      go(newc, size + 1);
      cand := cand{[2..Length(cand)]};
    od;
  end;
  go([1..k], 0);
  return best;
end;

cnt := rec(n := 0, eqmax := 0, cLess := 0, cMore := 0, chiMoreD := 0, chiPgt2 := 0, maxChiP := 0);
t0 := Runtime();
for ii in [FROM..TO] do
  r := TYPEDATA[ii + 1];
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  ksz := Size(K);
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  if ksz = 1 then N := G; else N := Normalizer(G, K); fi;
  adj := List([1..k], v -> []);
  adjP := List([1..k], v -> []);
  ne := 0; neP := 0;
  for a in [1..k] do
    for b in [a+1..k] do
      chi := [1..k]; chi[b] := a;
      S := StabOfColoring(G, orbs, chi, ksz);
      if Size(S) > ksz then
        Add(adj[a], b); Add(adj[b], a); ne := ne + 1;
        if Size(Intersection(S, N)) = ksz then
          Add(adjP[a], b); Add(adjP[b], a); neP := neP + 1;
        fi;
      fi;
    od;
  od;
  chiM := ChromaticNumber(k, adj);
  om := MaxClique(k, adj);
  chiP := ChromaticNumber(k, adjP);
  if chiP > 2 then cnt.chiPgt2 := cnt.chiPgt2 + 1; fi;
  if chiP > cnt.maxChiP then cnt.maxChiP := chiP; fi;
  cnt.n := cnt.n + 1;
  if r.c = Maximum(r.D, chiM) then cnt.eqmax := cnt.eqmax + 1; fi;
  if r.c < Maximum(r.D, chiM) then cnt.cLess := cnt.cLess + 1; fi;
  if r.c > Maximum(r.D, chiM) then cnt.cMore := cnt.cMore + 1; fi;
  if chiM > r.D then cnt.chiMoreD := cnt.chiMoreD + 1; fi;
  Print("G ", r.i, " m", r.m, " k=", k, " D", r.D, " c", r.c, " |E|=", ne, " chiM=", chiM, " omega=", om, " c-max(D,chiM)=", r.c - Maximum(r.D, chiM), " |E'|=", neP, " chiP=", chiP, "\n");
od;
Print("# 요약: 유형 ", cnt.n, "; c = max(D, chiM) 인 것 ", cnt.eqmax, ", c < max 인 것 ", cnt.cLess, ", c > max 인 것 ", cnt.cMore, "; chiM > D 인 것 ", cnt.chiMoreD, "; 비 N-변 그래프의 채색수가 2 초과인 것 ", cnt.chiPgt2, ", 최댓값 ", cnt.maxChiP, "; 시간 ", Int((Runtime() - t0) / 1000), "초\n");
QUIT;
