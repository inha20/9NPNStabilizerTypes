# scripts/check_d1_fpf_lattice_dump.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_d1_fpf_covers.g 와 같은 K(닫힌 A 에서 고정점이 없고 N_Γ(K) = K 인 닫힌 K; Γ = V ⋊ A, X = V 위의 치환군)마다
# Γ 안에서 K 와 Γ 사이의 닫힌 군들의 격자 L 을 통째로 적고 뫼비우스 함수 μ(K,H) 와 f(K) = Σ_H μ(K,H) 2^(k_H) 를 구한다.
# k_H 는 X 위의 H-궤도 수이다(Γ 는 X 위에서 이행하므로 k_Γ = 1). f(K) 는 K-궤도의 합집합 W 가운데 Stab_Γ(W) = K 인 것의 수이다
# (Stab_Γ(W) 는 닫혔고 W 는 그 궤도의 합집합이라 뫼비우스 반전이 성립한다). 노트 3절 "일반 n (7)" (파)의 명제 CV(덮개 정식화)를 수치로 확인하기 위한 자료이다.
# 줄 형식은 scripts/check_pstar_lattice_dump.g 와 같다(K 하나가 한 덩어리; 맨 위 H 는 Γ):
#   LAT 이름#류번호.번호 m=.. |A|=.. |K|=.. k=.. 궤도 [길이,..] kA=.. f=.. mu=.. 직접=..|-
#     H 번호 위수=.. kH=.. mu=.. 분할=[c1,...,ck]
#     원자 [번호,..]
#   END
# 류번호 는 A 의 부분군 켤레류 번호, 번호 는 그 류의 V-여군 켤레류 번호이다. kA 는 k_Γ, mu 는 μ(K,Γ). 직접 은 k 가 KBRUTE 이하일 때만 Γ 의 집합 안정화군으로 직접 센 값이다.
# 지수 |Γ : K| 가 IDXMAX 를 넘는 K 는 "LATSKIP ... 생략" 줄로 센다. DEDUP := true; 이면 (|A|, A 의 궤도 길이, |K|, K 의 궤도 길이, K 의 원소 (위수, 고정점 수) 분포)가 이미 나온 K 는 건너뛴다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'MM := 4; ASIZE := 100000; SMAXT := 7; Read("scripts/check_d1_fpf_lattice_dump.g");' < /dev/null
#   m = 5: MM := 5; ASIZE := 330000; SMAXT := 15; IDXMAX := 6000;
#   m = 6 의 기하적인 A1: NOREAD := true; NOQUIT := true; DEDUP := true; A1CAP := 60000; IDXMAX := 4000; Read("scripts/check_d1_fpf_lattice_dump.g"); Read("scripts/check_pstar_m6_geometric.g"); ...; QUIT_GAP(0);
# 한계: scripts/check_d1_fpf_covers.g 와 같다(닫힌 A 의 표본이거나 m = 5 에서는 전수; K 는 V-켤레류까지만 나누어 중복이 있을 수 있고 DEDUP 은 불변량이 같은 것만 건너뛴다).
if not IsBound(IDXMAX) then IDXMAX := 6000; fi;
if not IsBound(DEDUP) then DEDUP := false; fi;
if not IsBound(KBRUTE) then KBRUTE := 8; fi;
nFD := 0; nFDSkip := 0; nFDDup := 0; nFDLat := 0; nFDAtom := 0; nFDBrute := 0; nFDBad := 0; nFDOdd := 0; fdSeen := [];
CompactList := function(l)
  return Concatenation("[", JoinStringsWithSeparator(List(l, String), ","), "]");
end;
# 각 K-궤도(orbsK[i])가 든 H-궤도의 번호를 처음 나온 순서로 다시 매겨 돌려준다(점 집합 pts 위에서)
OrbitClassesPts := function(H, orbsK, pts)
  local orbsH, cls, seen, i, rep, j, p;
  orbsH := Orbits(H, pts);
  cls := []; seen := [];
  for i in [1..Length(orbsK)] do
    rep := orbsK[i][1];
    j := PositionProperty(orbsH, o -> rep in o);
    p := Position(seen, j);
    if p = fail then Add(seen, j); p := Length(seen); fi;
    cls[i] := p;
  od;
  return cls;
end;
FPFLatticeDump := function(A, tag)
  local V, Gam, cc, ci, Kb, Wg, comps, jj, K, orbsK, idx, inter, closedL, P, sz, mu, i, kH, f, last, k, atoms, key, direct, mask, Wset, cnt, cntK;
  V := GG.V;
  Gam := ClosureGroup(V, A);
  cc := ConjugacyClassesSubgroups(A);
  cntK := 0;
  for ci in [1..Length(cc)] do
    Kb := Representative(cc[ci]);
    if Size(Kb) = 1 then continue; fi;
    if HasFixedVec(Kb) then continue; fi;
    Wg := ClosureGroup(V, Kb);
    comps := ComplementClassesRepresentatives(Wg, V);
    for jj in [1..Length(comps)] do
      K := comps[jj];
      orbsK := List(Orbits(K, [1..nn2]), Set);
      if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
      if Length(orbsK) < 2 then continue; fi;
      if Size(Normalizer(Gam, K)) <> Size(K) then continue; fi;
      if not ClosedInGroup(Gam, K, orbsK) then continue; fi;
      idx := Size(Gam) / Size(K);
      if idx > IDXMAX then
        nFDSkip := nFDSkip + 1;
        Print("LATSKIP ", tag, "#", ci, ".", jj, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 지수=", idx, " 생략\n");
        continue;
      fi;
      if DEDUP then
        key := [Size(A), SortedList(List(Orbits(A, [1..nn2]), Length)), Size(K), SortedList(List(orbsK, Length)),
                SortedList(List(Elements(K), g -> [Order(g), nn2 - NrMovedPoints(g)]))];
        if key in fdSeen then nFDDup := nFDDup + 1; continue; fi;
        Add(fdSeen, key);
      fi;
      inter := IntermediateSubgroups(Gam, K).subgroups;
      closedL := Filtered(inter, H -> ClosedInGroup(Gam, H, List(Orbits(H, [1..nn2]), Set)));
      P := Concatenation([K], closedL, [Gam]);
      sz := List(P, Size);
      SortParallel(sz, P);
      mu := [];
      for i in [1..Length(P)] do
        if i = 1 then mu[i] := 1;
        else
          mu[i] := -Sum(Filtered([1..i-1], t -> sz[t] < sz[i] and IsSubgroup(P[i], P[t])), t -> mu[t]);
        fi;
      od;
      last := Length(P);
      kH := List(P, H -> Length(Orbits(H, [1..nn2])));
      f := Sum([1..last], i -> mu[i] * 2^kH[i]);
      k := Length(orbsK);
      atoms := Filtered([2..last], t -> ForAll([2..t-1], l -> not (sz[l] < sz[t] and IsSubgroup(P[t], P[l]))));
      direct := "-";
      if k <= KBRUTE then
        cnt := 0;
        for mask in [0..2^k - 1] do
          Wset := Set(Concatenation(List(Filtered([1..k], i -> (QuoInt(mask, 2^(i-1)) mod 2) = 1), i -> orbsK[i])));
          if Size(Stabilizer(Gam, Wset, OnSets)) = Size(K) then cnt := cnt + 1; fi;
        od;
        direct := cnt;
        nFDBrute := nFDBrute + 1;
        if cnt <> f then nFDBad := nFDBad + 1; fi;
      fi;
      nFD := nFD + 1; cntK := cntK + 1; nFDLat := nFDLat + last; nFDAtom := nFDAtom + Length(atoms);
      if IsOddInt(mu[last]) then nFDOdd := nFDOdd + 1; fi;
      Print("LAT ", tag, "#", ci, ".", jj, " m=", MM, " |A|=", Size(A), " |K|=", Size(K), " k=", k, " 궤도 ", CompactList(List(orbsK, Length)),
            " kA=", kH[last], " f=", f, " mu=", mu[last], " 직접=", direct, "\n");
      for i in [1..last] do
        Print("  H ", i, " 위수=", sz[i], " kH=", kH[i], " mu=", mu[i], " 분할=", CompactList(OrbitClassesPts(P[i], orbsK, [1..nn2])), "\n");
      od;
      Print("  원자 ", CompactList(atoms), "\n");
      Print("END\n");
    od;
  od;
  return [Length(cc), cntK];
end;
TESTFUNC := FPFLatticeDump;
# NOREAD 가 있으면 함수만 정의하고 끝낸다(다른 스크립트, 예: scripts/check_pstar_m6_geometric.g 가 이어서 읽는다)
if not IsBound(NOREAD) then
  NOQUIT := true;
  Read("scripts/check_pstar_general.g");
  Print("# LATDUMP FPF 합계: K ", nFD, "개(지수가 커서 건너뜀 ", nFDSkip, "개, DEDUP 으로 같은 것 건너뜀 ", nFDDup, "개), 격자 원소 합 ", nFDLat, ", 원자 합 ", nFDAtom, ", μ(K,Γ) 홀수 ", nFDOdd, "개, 직접 센 ", nFDBrute, "개 가운데 공식과 어긋난 것 ", nFDBad, "개\n");
  QUIT_GAP(0);
fi;
