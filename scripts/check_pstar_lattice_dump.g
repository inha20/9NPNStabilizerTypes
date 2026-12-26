# scripts/check_pstar_lattice_dump.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_pstar_mobius.g 와 같은 (A, K)(명제 P*의 가정: 닫힌 A, K 닫힘, 0이 아닌 고정 벡터 없음, N_A(K) = K)마다
# K 와 A 사이의 닫힌 군들의 격자 L 을 통째로 적는다. 노트 3절 "일반 n (7)" (파)의 명제 CV(덮개 정식화)를 수치로 확인하기 위한 자료이다:
# L 에서 K 바로 위의 극소 원소(원자) H 마다 H-궤도가 만드는 K-궤도의 분할 π(H) 를 적고,
# 분석 쪽(scripts/analyze_cover_dump.py)이 이 분할만으로 f(K) = #{W : Stab_A(W) = K} 를 다시 센다.
# 줄 형식(K 하나가 한 덩어리):
#   LAT 이름#번호 m=.. |A|=.. |K|=.. k=.. 궤도 [길이,..] kA=.. f=.. mu=.. 직접=..|-
#     H 번호 위수=.. kH=.. mu=.. 분할=[c1,...,ck]
#     원자 [번호,..]
#   END
# 이름#번호 의 번호는 A 의 부분군 켤레류 번호이다. H 1 은 K 자신(분할 [1,...,k]), 마지막 번호는 A 이고 위수 순으로 나열한다.
# c_i 는 K-궤도 i 가 든 H-궤도의 번호(처음 나온 순서로 다시 매겼다). mu 는 μ(K,H), 첫 줄의 mu 는 μ(K,A).
# f 는 뫼비우스 공식값 Σ_H μ(K,H) 2^(k_H)(k_H 는 Ω 위 H-궤도 수), kA 는 k_A. 직접 은 k 가 KBRUTE 이하일 때만 집합 안정화군으로 직접 센 값("-" 이면 안 셌다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'MM := 4; ASIZE := 100000; SMAXT := 7; Read("scripts/check_pstar_lattice_dump.g");' < /dev/null
#   m = 5: MM := 5; ASIZE := 330000; SMAXT := 15;  m = 6 의 기하적인 A1: scripts/check_pstar_mobius.g 의 머리와 같은 꼴
#   (NOREAD := true; NOQUIT := true; A1CAP := 60000; Read("scripts/check_pstar_lattice_dump.g"); Read("scripts/check_pstar_m6_geometric.g"); ...; QUIT_GAP(0);)
# 한계: scripts/check_pstar_general.g 와 같다(닫힌 A 의 나열은 m = 5 에서 전수이고 m = 6 은 표본). 지수가 IDXMAX 보다 큰 K 는 건너뛴다.
if not IsBound(IDXMAX) then IDXMAX := 4000; fi;
if not IsBound(KBRUTE) then KBRUTE := 0; fi;
nLD := 0; nLDSkip := 0; nLDOdd := 0; nLDBrute := 0; nLDBad := 0; nLDLat := 0; nLDAtom := 0;
ClosedInA := function(A, H)
  local S2, o;
  S2 := A;
  for o in Orbits(H, Om) do S2 := Stabilizer(S2, Set(o), OnSets); od;
  return Size(S2) = Size(H);
end;
CompactList := function(l)
  return Concatenation("[", JoinStringsWithSeparator(List(l, String), ","), "]");
end;
# 각 K-궤도(orbsK[i])가 든 H-궤도의 번호를 처음 나온 순서로 다시 매겨 돌려준다
OrbitClasses := function(H, orbsK)
  local orbsH, cls, seen, i, rep, j, p;
  orbsH := Orbits(H, Om);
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
LatticeDumpTest := function(A, tag)
  local cc, ci, c, K, orbsK, S, o, idx, inter, closedL, P, sz, mu, i, j, kH, f, last, k, atoms, direct, mask, W, cnt;
  cc := ConjugacyClassesSubgroups(A);
  for ci in [1..Length(cc)] do
    c := cc[ci];
    K := Representative(c);
    if Size(K) = Size(A) or Size(K) = 1 then continue; fi;
    orbsK := List(Orbits(K, Om), Set);
    if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
    if Size(Normalizer(A, K)) <> Size(K) then continue; fi;
    S := A;
    for o in orbsK do S := Stabilizer(S, o, OnSets); od;
    if Size(S) <> Size(K) then continue; fi;
    idx := Size(A) / Size(K);
    if idx > IDXMAX then
      nLDSkip := nLDSkip + 1;
      Print("LATSKIP ", tag, "#", ci, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 지수=", idx, " 생략\n");
      continue;
    fi;
    inter := IntermediateSubgroups(A, K).subgroups;
    closedL := Filtered(inter, H -> ClosedInA(A, H));
    P := Concatenation([K], closedL, [A]);
    sz := List(P, Size);
    SortParallel(sz, P);
    mu := [];
    for i in [1..Length(P)] do
      if i = 1 then mu[i] := 1;
      else
        mu[i] := -Sum(Filtered([1..i-1], j -> sz[j] < sz[i] and IsSubgroup(P[i], P[j])), j -> mu[j]);
      fi;
    od;
    last := Length(P);
    kH := List(P, H -> Length(Orbits(H, Om)));
    f := Sum([1..last], i -> mu[i] * 2^kH[i]);
    k := Length(orbsK);
    atoms := Filtered([2..last], j -> ForAll([2..j-1], l -> not (sz[l] < sz[j] and IsSubgroup(P[j], P[l]))));
    direct := "-";
    if k <= KBRUTE then
      cnt := 0;
      for mask in [0..2^k - 1] do
        W := Set(Concatenation(List(Filtered([1..k], i -> (QuoInt(mask, 2^(i-1)) mod 2) = 1), i -> orbsK[i])));
        if Size(Stabilizer(A, W, OnSets)) = Size(K) then cnt := cnt + 1; fi;
      od;
      direct := cnt;
      nLDBrute := nLDBrute + 1;
      if cnt <> f then nLDBad := nLDBad + 1; fi;
    fi;
    nLD := nLD + 1; nLDLat := nLDLat + last; nLDAtom := nLDAtom + Length(atoms);
    if IsOddInt(mu[last]) then nLDOdd := nLDOdd + 1; fi;
    Print("LAT ", tag, "#", ci, " m=", MM, " |A|=", Size(A), " |K|=", Size(K), " k=", k, " 궤도 ", CompactList(List(orbsK, Length)),
          " kA=", kH[last], " f=", f, " mu=", mu[last], " 직접=", direct, "\n");
    for i in [1..last] do
      Print("  H ", i, " 위수=", sz[i], " kH=", kH[i], " mu=", mu[i], " 분할=", CompactList(OrbitClasses(P[i], orbsK)), "\n");
    od;
    Print("  원자 ", CompactList(atoms), "\n");
    Print("END\n");
  od;
  return [Length(cc), nLD];
end;
TESTFUNC := LatticeDumpTest;
# NOREAD 가 있으면 함수만 정의하고 끝낸다(다른 스크립트, 예: scripts/check_pstar_m6_geometric.g 가 이어서 읽는다)
if not IsBound(NOREAD) then
  NOQUIT := true;
  Read("scripts/check_pstar_general.g");
  Print("# LATDUMP 합계: K ", nLD, "개(지수가 커서 건너뜀 ", nLDSkip, "개), 격자 원소 합 ", nLDLat, ", 원자 합 ", nLDAtom, ", μ(K,A) 홀수 ", nLDOdd, "개, 직접 센 ", nLDBrute, "개 가운데 공식과 어긋난 것 ", nLDBad, "개\n");
  QUIT_GAP(0);
fi;
