# scripts/check_pstar_counterexample_plus_coordinate.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (18)에서 만든 반례 K = GL(r,2) x C_2 (닫힌 A = GL(2r,2), D = 1, 안 나타남)에 자명한 좌표 EXTRA개를 더한 변형의 점검.
# 변형: m = 2r + EXTRA, K' = diag(K, 1) <= GL(m,2), Gamma = AGL(m,2). 목적은 D >= 2인 같은 모양에서 c <= D + 1(추측 R)이 서는지 보는 것이다.
# 하는 일: (1) K'-궤도(0 포함, X = F_2^m 위)의 크기. (2) 닫힘: 모든 K'-궤도를 집합으로 제자리에 두는 AGL(m,2)의 원소 수가 |K'|인지.
#   (3) D = 2의 손 논증(출력에 줄로 적는다). (4) K'-궤도의 부류 수가 CMAX 이하인 분할마다 각 부류의 합집합을 모두 제자리에 두는 AGL(m,2)의 원소 수를 세어 |K'|와 같은 분할(곧 Stab = K'인 색칠)을 찾는다.
#   Stab = K'인 분할이 있으면 그 최소 부류 수가 c(K')이다(c = D = 2이면 K'는 나타난다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 5g -c 'RR := 3; EXTRA := 1; CMAX := 3; Read("scripts/check_pstar_counterexample_plus_coordinate.g");' < /dev/null
#   RR: r(기본 3). EXTRA: 더하는 자명 좌표 수(기본 1). CMAX: 부류 수 상한(기본 3). MAXPRINT: 적어 줄 Stab = K'인 분할의 최대 수(기본 12; 개수는 끝에 센다). STEPS: 진행 줄 간격(기본 0 = 적지 않는다).
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(RR) then RR := 3; fi;
if not IsBound(EXTRA) then EXTRA := 1; fi;
if not IsBound(CMAX) then CMAX := 3; fi;
if not IsBound(STEPS) then STEPS := 0; fi;
if not IsBound(MAXPRINT) then MAXPRINT := 12; fi;

SetPartitionsUpTo := function(items, cmax)
  local parts, rec_;
  parts := [];
  rec_ := function(cur, rest)
    local b, i;
    if Length(rest) = 0 then Add(parts, List(cur, ShallowCopy)); return; fi;
    b := rest[1];
    for i in [1..Length(cur)] do
      Add(cur[i], b); rec_(cur, rest{[2..Length(rest)]}); Remove(cur[i]);
    od;
    if Length(cur) < cmax then
      Add(cur, [b]); rec_(cur, rest{[2..Length(rest)]}); Remove(cur);
    fi;
  end;
  rec_([], items);
  return parts;
end;

t0 := Runtime();
m0 := 2*RR; m := m0 + EXTRA; F := GF(2); one := One(F);
BlockDiagK := function(g)
  local M, i, j, e;
  M := NullMat(m, m, F);
  for i in [1..RR] do for j in [1..RR] do
    M[i][j] := g[i][j]; M[RR+i][RR+j] := g[i][j];
  od; od;
  for e in [1..EXTRA] do M[m0+e][m0+e] := one; od;
  return ImmutableMatrix(F, M);
end;
Swp := NullMat(m, m, F);
for i in [1..RR] do Swp[i][RR+i] := one; Swp[RR+i][i] := one; od;
for e in [1..EXTRA] do Swp[m0+e][m0+e] := one; od;
Swp := ImmutableMatrix(F, Swp);
Kgens := Concatenation(List(GeneratorsOfGroup(GL(RR, 2)), BlockDiagK), [Swp]);
allv := Elements(F^m);
G := GL(m, 2);
gensL := List(GeneratorsOfGroup(G), g -> Permutation(g, allv, OnRight));
gensT := List([1..m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
Gam := Group(Concatenation(gensL, gensT));
PKx := Group(List(Kgens, g -> Permutation(g, allv, OnRight)));
Print("PLUS r=", RR, " 여분 좌표 ", EXTRA, " m=", m, " |AGL|=", Size(Gam), " |K'|=", Size(PKx), "\n");
orbsX := List(Orbits(PKx, [1..Length(allv)]), Set);
SortBy(orbsX, o -> [Length(o), o[1]]);
k := Length(orbsX);
Print("PLUS K'-궤도 수 ", k, " 크기 ", List(orbsX, Length), "\n");
S := Gam;
for o in orbsX do S := Stabilizer(S, o, OnSets); od;
Print("PLUS 닫힘: 모든 K'-궤도를 고정하는 AGL의 원소 수 ", Size(S), " K'와 같다: ", S = PKx, "\n");
Print("PLUS (N~는 K'-궤도를 크기를 보존하며 순열하고 크기 1, 7, 14, 42가 각각 두 번씩이라 C_2^4의 부분군이며 평행이동 t_e가 네 쌍을 모두 맞바꾸므로 D = 2이다)\n");
Print("PLUS 준비 ", (Runtime() - t0)/1000., "초\n");
parts := SetPartitionsUpTo([1..k], CMAX);
Print("PLUS 부류 수가 ", CMAX, " 이하인 분할 ", Length(parts), "개\n");
best := infinity; nHit := 0; cnt := 0;
for P in parts do
  Sg := Gam;
  for B in P do Sg := Stabilizer(Sg, Union(orbsX{B}), OnSets); od;
  cnt := cnt + 1;
  if Size(Sg) = Size(PKx) then
    nHit := nHit + 1;
    if Length(P) < best then best := Length(P); fi;
    if nHit <= MAXPRINT then Print("PLUS 안정화군이 K'인 색칠 ", P, "\n"); fi;
  fi;
  if STEPS > 0 and cnt mod STEPS = 0 then Print("PLUS 진행 ", cnt, "/", Length(parts), " ", (Runtime() - t0)/1000., "초\n"); fi;
od;
Print("PLUS 부류 수 ", CMAX, " 이하로 Stab = K'인 색칠의 수(색 이름을 구별하지 않은 분할의 수) ", nHit, " 최소 부류 수 ", best, "\n");
Print("PLUS 끝 ", (Runtime() - t0)/1000., "초\n");
QUIT_GAP(0);
