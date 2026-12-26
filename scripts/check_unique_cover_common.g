# scripts/check_unique_cover_common.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 아래 점검 스크립트가 Read 하는 공통 함수: check_good_orbit_rules.g, check_regular_orbit_rule.g, inspect_diamond_types.g.
# StabTrivialCol(Nt, chi): 색칠 chi 의 Nt-안정자가 자명한가. RegularReps(Nt, k, d): d색 정칙 색칠(Nt-안정자가 자명)의 대표(Nt-궤도마다 하나; 많으면 MAXREP 개를 시드 고정으로 뽑거나 무작위로 모은다).
# StabOfColoring(G, orbs, chi, ksz): 색칠 chi 의 Stab_G. ClosureInS(S, H, n): S 안에서 H 의 닫힘. 코드는 scripts/check_atom_lemma.g 의 같은 이름의 함수와 같다.
# 저장소 맨 위 폴더에서 Read("scripts/check_unique_cover_common.g"); 로 읽는다.
When := function(c, a, b) if c then return a; else return b; fi; end;
LIMIT := 70000; MAXREP := 60; TRIES := 4000; IDXMAX := 3000;
Reset(GlobalMersenneTwister, 20261226);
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

RegularReps := function(Nt, k, d)
  local sz, res, os, o, chi, t, all;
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
    all := Length(res);
    if all > MAXREP then res := List(Set(List([1..MAXREP], i -> Random([1..all]))), i -> res[i]); fi;
    return rec(reps := res, exhaustive := (all <= MAXREP), total := all);
  fi;
  for t in [1..TRIES] do
    chi := List([1..k], i -> Random([1..d]));
    if StabTrivialCol(Nt, chi) then
      Add(res, chi);
      if Length(res) >= MAXREP then break; fi;
    fi;
  od;
  return rec(reps := res, exhaustive := false, total := Length(res));
end;

StabOfColoring := function(G, orbs, chi, ksz)
  local H, c, idx;
  H := G;
  for c in Set(chi) do
    idx := Filtered([1..Length(chi)], j -> chi[j] = c);
    H := Stabilizer(H, Union(orbs{idx}), OnSets);
    if Size(H) = ksz then return H; fi;
  od;
  return H;
end;

# S 안에서 H 의 닫힘(= H 의 모든 궤도를 고정하는 S 의 원소 전체)
ClosureInS := function(S, H, n)
  local T, B;
  T := S;
  for B in Orbits(H, [1..n]) do
    T := Stabilizer(T, Set(B), OnSets);
    if Size(T) = Size(H) then return T; fi;
  od;
  return T;
end;

