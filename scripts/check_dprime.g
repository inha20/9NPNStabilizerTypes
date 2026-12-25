# scripts/check_dprime.g
# 노트 3절 "일반 n (7)" (파): Ñ-정칙이면서 쌍 병합 그래프 M 의 진짜 채색인 D-색칠이 있는지(D' = D 인지)를 유형마다 센다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. 명제 Q(c)에 의해 c >= max(D, χ(M)) 이고, c = D + 1 인 유형에서 이 하계 D 가 왜 못 닿는지를 가르려는 것이다.
#   D' = D 이면 정칙이고 M-채색인 D-색칠이 있다. 그런데도 c = D + 1 이면 걸림돌은 쌍 병합이 아닌 닫힌 겹군(원자)이다.
#   D' > D 이면 정칙이면서 M-채색인 D-색칠이 없다(χ(M) > D 이면 늘 그렇다).
#   c = D 인 유형에서는 안정화군이 K 인 D-색칠이 정칙이고 M-채색이므로 D' = D 이어야 한다(줄 F 가 나오면 위반이다).
# 출력 줄: E i k D c |E| 정칙 D-색칠 개수(전수/표본) 그 가운데 M-채색 개수 판정. 마지막에 요약.
#
# 사용 (저장소 맨 위 폴더에서; 입력 typedata_*.g 는 scripts/dump_to_gap_data.py 로 만든다):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_dprime.g");' < /dev/null
#   선택: FROM := a; TO := b;  LIMIT := 70000;  MAXREP := 100000;  TRIES := 20000;  SEED := 20261226;
# 한계: 정칙 D-색칠은 D^k <= LIMIT 이면 모두 열거하고(판정이 확정이다) 아니면 TRIES 개의 무작위 색칠에서 모은다(그 경우 "표본이라 불확실"로 센다).

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(DATAFILE) then Error("DATAFILE"); fi;
if not IsBound(LIMIT) then LIMIT := 70000; fi;
if not IsBound(MAXREP) then MAXREP := 100000; fi;
if not IsBound(TRIES) then TRIES := 20000; fi;
if not IsBound(SEED) then SEED := 20261226; fi;
Read(DATAFILE);
if not IsBound(FROM) then FROM := 0; fi;
if not IsBound(TO) then TO := Length(TYPEDATA) - 1; fi;
Reset(GlobalMersenneTwister, SEED);
When := function(c, a, b) if c then return a; else return b; fi; end;
StabTrivialCol := function(Nt, chi)
  local H, c, S;
  H := Nt;
  for c in Set(chi) do
    S := Filtered([1..Length(chi)], i -> chi[i] = c);
    H := Stabilizer(H, S, OnSets);
    if Size(H) = 1 then return true; fi;
  od;
  return Size(H) = 1;
end;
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
# 정칙 d-색칠 전부(가능하면) 또는 무작위 표본
AllRegular := function(Nt, k, d)
  local sz, res, os, o, chi, t;
  sz := Size(Nt);
  res := [];
  if d^k <= LIMIT then
    if d = 2 then
      os := Orbits(Nt, Combinations([1..k]), OnSets);
      for o in os do
        if Length(o) = sz then Add(res, List([1..k], i -> When(i in o[1], 2, 1))); fi;
      od;
    else
      os := Orbits(Nt, Tuples([1..d], k), Permuted);
      for o in os do
        if Length(o) = sz then Add(res, o[1]); fi;
      od;
    fi;
    return rec(reps := res, exh := true);
  fi;
  for t in [1..TRIES] do
    chi := List([1..k], i -> Random([1..d]));
    if StabTrivialCol(Nt, chi) then Add(res, chi); fi;
  od;
  return rec(reps := res, exh := false);
end;

cnt := rec(n := 0, cD1 := 0, cD1_Dprime_D := 0, cD1_Dprime_D1 := 0, cD1_unknown := 0, cD := 0, cD_Dprime_gt := 0);
for ii in [FROM..TO] do
  r := TYPEDATA[ii + 1];
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  ksz := Size(K);
  N := Normalizer(G, K);
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  edges := [];
  for a in [1..k] do
    for b in [a+1..k] do
      chi := [1..k]; chi[b] := a;
      S := StabOfColoring(G, orbs, chi, ksz);
      if Size(S) > ksz then Add(edges, [a, b]); fi;
    od;
  od;
  d := r.D;
  RR := AllRegular(Nt, k, d);
  proper := Filtered(RR.reps, chi -> ForAll(edges, e -> chi[e[1]] <> chi[e[2]]));
  cnt.n := cnt.n + 1;
  if r.c = d + 1 then
    cnt.cD1 := cnt.cD1 + 1;
    if Length(proper) > 0 then cnt.cD1_Dprime_D := cnt.cD1_Dprime_D + 1; st := "D'=D (c=D+1 은 비 쌍 합침 원자 때문)";
    elif RR.exh then cnt.cD1_Dprime_D1 := cnt.cD1_Dprime_D1 + 1; st := "D'>D (정칙이면서 M-채색인 D-색칠이 없다)";
    else cnt.cD1_unknown := cnt.cD1_unknown + 1; st := "표본이라 불확실"; fi;
    Print("E ", r.i, " k=", k, " D", d, " c", r.c, " |E|=", Length(edges), " 정칙 D-색칠 ", Length(RR.reps), (When(RR.exh, "(전수)", "(표본)")), " 그 가운데 M-채색 ", Length(proper), " ", st, "\n");
  else
    cnt.cD := cnt.cD + 1;
    if Length(proper) = 0 and RR.exh then cnt.cD_Dprime_gt := cnt.cD_Dprime_gt + 1; Print("F ", r.i, " c=D 인데 정칙이면서 M-채색인 D-색칠이 없다(전수)\n"); fi;
  fi;
od;
Print("# 요약: 유형 ", cnt.n, "; c = D+1 인 것 ", cnt.cD1, " (D' = D ", cnt.cD1_Dprime_D, ", D' > D ", cnt.cD1_Dprime_D1, ", 불확실 ", cnt.cD1_unknown, "); c = D 인 것 ", cnt.cD, " (그 가운데 D' > D ", cnt.cD_Dprime_gt, ")\n");
QUIT;
