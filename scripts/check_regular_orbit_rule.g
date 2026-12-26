# scripts/check_regular_orbit_rule.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 정칙 D-색칠 chi0 (S > K) 마다 정칙 K-궤도(|o| = |K|)가 있는 쌍을 세고, 그 가운데 좋은 o 가 전혀 없는 쌍과 S-궤도가 아닌 정칙 궤도가 모두 좋지는 않은 쌍을 센다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_regular_orbit_rule.g");' < /dev/null   (typedata_m5_n7.g, typedata_m5_aplus.g 도 같은 꼴; 정칙 색칠은 유형마다 최대 60개)
# 출력은 "# 정칙 궤도 점검" 한 줄이다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
Read(DATAFILE);
Read("scripts/check_unique_cover_common.g");
if not IsBound(FROM) then FROM := 0; fi;
if not IsBound(TO) then TO := Length(TYPEDATA) - 1; fi;
tot := rec(pairs := 0, withReg := 0, regNonSbad := 0, regNonSall := 0, allNonSbad := 0, badPairsWithReg := 0, regTypeSamples := []);
for ii in [FROM..TO] do
  r := TYPEDATA[ii + 1];
  if r.D < 2 then continue; fi;
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  ksz := Size(K);
  if ksz = 1 then N := G; else N := Normalizer(G, K); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  RR := RegularReps(Nt, k, r.D);
  for chi in RR.reps do
    S := StabOfColoring(G, orbs, chi, ksz);
    if Size(S) = ksz then continue; fi;
    tot.pairs := tot.pairs + 1;
    sorbs := List(Orbits(S, [1..n]), Set);
    J := List([1..k], j -> Size(Stabilizer(S, orbs[j], OnSets)));
    good := List([1..k], j -> J[j] = ksz);
    reg := Filtered([1..k], j -> Length(orbs[j]) = ksz);
    if Length(reg) = 0 then continue; fi;
    tot.withReg := tot.withReg + 1;
    if not ForAny(good, x -> x) then tot.badPairsWithReg := tot.badPairsWithReg + 1; fi;
    regNonS := Filtered(reg, j -> not (orbs[j] in sorbs));
    if Length(regNonS) = 0 then continue; fi;
    if not ForAll(regNonS, j -> good[j]) then
      tot.regNonSbad := tot.regNonSbad + 1;
      if Length(tot.regTypeSamples) < 6 then Add(tot.regTypeSamples, [r.i, Size(S), List(orbs, Length), J, regNonS]); fi;
    fi;
  od;
od;
Print("# 정칙 궤도 점검: S>K 쌍 ", tot.pairs, "; 정칙 K-궤도(|o|=|K|)가 있는 쌍 ", tot.withReg, "; 그 가운데 좋은 o*가 없는 쌍 ", tot.badPairsWithReg,
      "; S-궤도가 아닌 정칙 궤도가 모두 좋지는 않은 쌍 ", tot.regNonSbad, "; 예 ", tot.regTypeSamples, "\n");
QUIT;
