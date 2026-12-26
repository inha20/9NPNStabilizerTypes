# scripts/check_good_orbit_rules.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 정칙 D-색칠 chi0 (S = Stab_Γ(chi0) > K) 마다 "좋은 K-궤도 o (Stab_S(o) = K)"가 어느 궤도인지에 규칙이 있는지 센다: 가장 큰 K-궤도가 좋은가, S-궤도가 아닌 K-궤도 가운데 가장 큰 것이 좋은가, 정칙 K-궤도(|o| = |K|)가 있으면 그 가운데 좋은 것이 있는가.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_good_orbit_rules.g");' < /dev/null   (typedata_m5_n7.g, typedata_m5_aplus.g 도 같은 꼴; 정칙 색칠은 유형마다 최대 60개)
# 출력은 "# 규칙 점검" 한 줄이다. 좋은 o 가 아예 없는 쌍의 수가 첫 항목이다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
Read(DATAFILE);
Read("scripts/check_unique_cover_common.g");
if not IsBound(FROM) then FROM := 0; fi;
if not IsBound(TO) then TO := Length(TYPEDATA) - 1; fi;
tot := rec(pairs := 0, bad := 0, maxAnyF := 0, maxAllF := 0, nonSmaxAnyF := 0, nonSmaxAllF := 0, notSorbAnyF := 0, regGoodF := 0, withReg := 0,
           kfixedGood := 0, minNonFixAnyF := 0, goodSizes := []);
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
    good := []; sizes := List(orbs, Length);
    for j in [1..k] do
      Jp := Stabilizer(S, orbs[j], OnSets);
      good[j] := (Size(Jp) = ksz);
    od;
    if not ForAny(good, x -> x) then tot.bad := tot.bad + 1; continue; fi;
    mx := Maximum(sizes);
    mxIdx := Filtered([1..k], j -> sizes[j] = mx);
    if not ForAny(mxIdx, j -> good[j]) then tot.maxAnyF := tot.maxAnyF + 1; fi;
    if not ForAll(mxIdx, j -> good[j]) then tot.maxAllF := tot.maxAllF + 1; fi;
    # S-궤도가 아닌 K-궤도들(나눠진 것)
    nonS := Filtered([1..k], j -> not (orbs[j] in sorbs));
    mx2 := Maximum(sizes{nonS});
    idx2 := Filtered(nonS, j -> sizes[j] = mx2);
    if not ForAny(idx2, j -> good[j]) then tot.nonSmaxAnyF := tot.nonSmaxAnyF + 1; fi;
    if not ForAll(idx2, j -> good[j]) then tot.nonSmaxAllF := tot.nonSmaxAllF + 1; fi;
    # K 가 정칙인 궤도(|o| = |K|)가 있으면 그 가운데 좋은 것이 있는가
    reg := Filtered([1..k], j -> sizes[j] = ksz);
    if Length(reg) > 0 then
      tot.withReg := tot.withReg + 1;
      if not ForAny(reg, j -> good[j]) then tot.regGoodF := tot.regGoodF + 1; fi;
    fi;
    Append(tot.goodSizes, List(Filtered([1..k], j -> good[j]), j -> sizes[j] / ksz));
  od;
od;
tot.goodSizes := Collected(tot.goodSizes);
Print("# 규칙 점검: (유형, 색칠) 쌍 중 S>K 인 것 ", tot.pairs, "; 좋은 o* 가 아예 없는 쌍 ", tot.bad,
      "; 좋은 o* 가 있는 쌍에서: 최대 크기 K-궤도 중 좋은 것이 없는 쌍 ", tot.maxAnyF, ", 최대 크기 궤도가 모두 좋지는 않은 쌍 ", tot.maxAllF,
      "; S-궤도가 아닌 K-궤도 중 최대 크기에 좋은 것이 없는 쌍 ", tot.nonSmaxAnyF, ", 그것들이 모두 좋지는 않은 쌍 ", tot.nonSmaxAllF,
      "; 정칙 K-궤도(|o|=|K|)가 있는 쌍 ", tot.withReg, " 가운데 그 가운데 좋은 것이 없는 쌍 ", tot.regGoodF,
      "; 좋은 궤도의 |o|/|K| 분포 ", tot.goodSizes, "\n");
QUIT;
