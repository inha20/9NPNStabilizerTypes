# scripts/check_abstract_good_orbit.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 순열군 일반에서 "좋은 K-궤도 o (Stab_S(o) = K)가 있는가"와 "S-궤도가 아닌 정칙 K-궤도(|o| = |K|)는 늘 좋은가"를 시험한다.
# 쌍 (S, K): S 는 BASE 의 부분군 켤레류(자명군 제외), K < S 는 S 안에서 닫히고(자기 궤도를 모두 제자리에 두는 S 의 원소가 K 뿐) N_S(K) = K 인 것. 노트 3절 (파)에서 Γ 의 자리에 S 를 둔 설정이고 K ∩ V = 1 은 요구하지 않는다.
# BASE: 대칭군 S_n (n = NMIN..NMAX; 기본 2..7), AGL(3,2) = TransitiveGroup(8,48), S_8 (WITH8 이 true 일 때; 기본 true).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'NMIN := 2; NMAX := 7; WITH8 := true; Read("scripts/check_abstract_good_orbit.g");' < /dev/null
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
RunBase := function(BASE, n, label)
  local cntS, cntPairs, cntReg, cntBad, cntNoGood, samples, noGoodSamples, cS, S, cK, K, orbs, cl, B, sorbs, J, reg, t0;
  t0 := Runtime();
  cntS := 0; cntPairs := 0; cntReg := 0; cntBad := 0; cntNoGood := 0; samples := []; noGoodSamples := [];
  for cS in ConjugacyClassesSubgroups(BASE) do
    S := Representative(cS);
    if Size(S) = 1 then continue; fi;
    cntS := cntS + 1;
    for cK in ConjugacyClassesSubgroups(S) do
      K := Representative(cK);
      if Size(K) = Size(S) then continue; fi;
      if Size(Normalizer(S, K)) <> Size(K) then continue; fi;
      orbs := List(Orbits(K, [1..n]), Set);
      cl := S;
      for B in orbs do cl := Stabilizer(cl, B, OnSets); if Size(cl) = Size(K) then break; fi; od;
      if Size(cl) <> Size(K) then continue; fi;
      cntPairs := cntPairs + 1;
      sorbs := List(Orbits(S, [1..n]), Set);
      J := List(orbs, o -> Size(Stabilizer(S, o, OnSets)));
      if not ForAny(J, j -> j = Size(K)) then
        cntNoGood := cntNoGood + 1;
        if Length(noGoodSamples) < 6 then Add(noGoodSamples, [Size(S), Size(K), List(orbs, Length), J, List(sorbs, Length)]); fi;
      fi;
      reg := Filtered([1..Length(orbs)], j -> Length(orbs[j]) = Size(K) and not (orbs[j] in sorbs));
      if Length(reg) > 0 then
        cntReg := cntReg + 1;
        if ForAny(reg, j -> J[j] <> Size(K)) then
          cntBad := cntBad + 1;
          if Length(samples) < 4 then Add(samples, [Size(S), Size(K), List(orbs, Length), J, List(sorbs, Length)]); fi;
        fi;
      fi;
    od;
  od;
  Print(label, " (n=", n, "): S 류 ", cntS, "; (S,K) 쌍(K 닫힘, N_S(K)=K, K<S) ", cntPairs, "; 좋은 o 가 전혀 없는 쌍 ", cntNoGood,
        "; S-궤도가 아닌 정칙 K-궤도가 있는 쌍 ", cntReg, " 가운데 J(o) != K 인 정칙 궤도가 있는 쌍 ", cntBad, "; 시간 ", Int((Runtime() - t0) / 1000), "초\n");
  Print("   좋은 o 가 없는 쌍의 예(|S|, |K|, K-궤도 크기, |J(o)|, S-궤도 크기): ", noGoodSamples, "\n");
  Print("   정칙 궤도가 안 좋은 쌍의 예: ", samples, "\n");
end;
if not IsBound(NMIN) then NMIN := 2; fi;
if not IsBound(NMAX) then NMAX := 7; fi;
if not IsBound(WITH8) then WITH8 := true; fi;
for nn in [NMIN..NMAX] do
  RunBase(SymmetricGroup(nn), nn, Concatenation("S_", String(nn)));
od;
if WITH8 then
  AGL32 := TransitiveGroup(8, 48);
  Print("# AGL(3,2) = TransitiveGroup(8,48): 위수 ", Size(AGL32), ", 3-이행 ", Transitivity(AGL32), "\n");
  RunBase(AGL32, 8, "AGL(3,2)");
  RunBase(SymmetricGroup(8), 8, "S_8");
fi;
QUIT;
