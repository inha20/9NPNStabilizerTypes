# scripts/check_d1_fpf_covers.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_d1_fixed_point_free.g 가 모으는 K(닫힌 A 에서 고정점이 없고 N_Γ(K) = K 인 닫힌 K)마다 Γ = V ⋊ A 안에서 K 위의 닫힌 덮개의 개수 t 와 모양을 센다.
# 명제 T(b)에 의해 t <= 2 이면 K 는 나타난다(노트 3절 "일반 n (7)" (파)의 (15)). scripts/check_pstar_covers.g 의 고정점이 없는 경우 판이다.
# 닫힘은 Γ 안에서 판정한다(저장소의 ClosedInGroup). 지수 |Γ : K| 가 IDXMAX 를 넘는 K 는 "생략"하고 센다.
# 줄 "FPFCOVER 이름 |A|=.. |K|=.. k=.. 지수=.. 중간군 .. 닫힌 중간군 .. 덮개 t개 위수 [..] δ [..] Σ2^-δ=.." (k 는 K-궤도 수, δ = k - (H-궤도 수)), t >= 3 이면 "FPFCOVER3 .." 를 더 적는다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 5g -c 'MM := 5; ASIZE := 330000; SMAXT := 15; IDXMAX := 6000; Read("scripts/check_d1_fpf_covers.g");' < /dev/null
#   m = 6 의 기하적인 A1: gap -q -o 5g -c 'NOREAD := true; NOQUIT := true; A1CAP := 60000; Read("scripts/check_d1_fpf_covers.g"); Read("scripts/check_pstar_m6_geometric.g"); Print(...); QUIT_GAP(0);' < /dev/null
# DEDUP := true; 로 부르면 (|A|, A의 궤도 길이, |K|, K의 궤도 길이, K의 원소의 (위수, 고정점 수) 분포)가 이미 나온 K 는 덮개를 다시 세지 않고 건너뛴다(같은 A 안에서 서로 켤레가 아닌 부분군 류가 같은 모양으로 수십 번 나오는 m = 6 의 PLine 에서 시간을 줄이려는 것이고, 모양이 같아도 켤레가 아닌 K 를 하나로 보는 표본 방식이다).
# 한계: scripts/check_d1_fixed_point_free.g 와 같다(닫힌 A 의 표본이거나 m = 5 에서는 전수). K 는 V-켤레류까지만 나누어 중복이 있을 수 있다.
if not IsBound(IDXMAX) then IDXMAX := 6000; fi;
if not IsBound(DEDUP) then DEDUP := false; fi;
nFC := 0; nFCSkip := 0; nFCDup := 0; fcHist := []; fcSeen := [];
FPFCoverTest := function(A, tag)
  local V, Gam, cc, c, Kb, W, comps, K, orbsK, idx, inter, closedL, cl, covers, t, dl, sumInv, cnt, key;
  V := GG.V;
  Gam := ClosureGroup(V, A);
  cc := ConjugacyClassesSubgroups(A);
  cnt := 0;
  for c in cc do
    Kb := Representative(c);
    if Size(Kb) = 1 then continue; fi;
    if HasFixedVec(Kb) then continue; fi;
    W := ClosureGroup(V, Kb);
    comps := ComplementClassesRepresentatives(W, V);
    for K in comps do
      orbsK := List(Orbits(K, [1..nn2]), Set);
      if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
      if Length(orbsK) < 2 then continue; fi;
      if Size(Normalizer(Gam, K)) <> Size(K) then continue; fi;
      if not ClosedInGroup(Gam, K, orbsK) then continue; fi;
      idx := Size(Gam) / Size(K);
      if idx > IDXMAX then
        nFCSkip := nFCSkip + 1;
        Print("FPFCOVER ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 지수=", idx, " 생략\n");
        continue;
      fi;
      if DEDUP then
        key := [Size(A), SortedList(List(Orbits(A, [1..nn2]), Length)), Size(K), SortedList(List(orbsK, Length)),
                SortedList(List(Elements(K), g -> [Order(g), nn2 - NrMovedPoints(g)]))];
        if key in fcSeen then nFCDup := nFCDup + 1; continue; fi;
        Add(fcSeen, key);
      fi;
      inter := IntermediateSubgroups(Gam, K).subgroups;
      closedL := Filtered(inter, H -> ClosedInGroup(Gam, H, List(Orbits(H, [1..nn2]), Set)));
      cl := Concatenation(closedL, [Gam]);
      covers := Filtered(cl, H1 -> not ForAny(cl, H2 -> Size(H2) < Size(H1) and IsSubgroup(H1, H2)));
      t := Length(covers);
      dl := List(covers, H -> Length(orbsK) - Length(Orbits(H, [1..nn2])));
      sumInv := Sum(dl, d -> 1 / 2^d);
      nFC := nFC + 1; cnt := cnt + 1;
      if not IsBound(fcHist[t]) then fcHist[t] := 0; fi;
      fcHist[t] := fcHist[t] + 1;
      Print("FPFCOVER ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 지수=", idx, " 중간군 ", Length(inter), " 닫힌 중간군 ", Length(closedL),
            " 덮개 ", t, "개 위수 ", List(covers, Size), " δ ", dl, " Σ2^-δ=", sumInv, "\n");
      if t >= 3 then
        Print("FPFCOVER3 ", tag, " |A|=", Size(A), " |K|=", Size(K), " 궤도 ", List(orbsK, Length), " 덮개 위수 ", List(covers, Size), "\n");
      fi;
    od;
  od;
  return [Length(cc), cnt];
end;
TESTFUNC := FPFCoverTest;
# NOREAD 가 있으면 함수만 정의하고 끝낸다(다른 스크립트, 예: scripts/check_pstar_m6_geometric.g 가 이어서 읽는다)
if not IsBound(NOREAD) then
  NOQUIT := true;
  Read("scripts/check_pstar_general.g");
  Print("# FPFCOVER 합계: K ", nFC, "개(지수가 커서 건너뜀 ", nFCSkip, "개, DEDUP 으로 같은 것 건너뜀 ", nFCDup, "개), 덮개 수 t 의 분포 ", List(Filtered([1..Length(fcHist)], i -> IsBound(fcHist[i])), i -> [i, fcHist[i]]), "\n");
  QUIT_GAP(0);
fi;
