# scripts/check_pstar_covers.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 명제 P*(노트 3절 "일반 n (7)" (파)의 (14))의 K 마다 K 위의 닫힌 덮개(A 안에서 K 보다 큰 닫힌 군 가운데 극소인 것)의 개수 t 와 모양을 센다.
# 명제 T(b)에 의해 t <= 2 이면 K 는 나타난다. t >= 3 인 K 만 안 나타날 수 있으므로 "D = 1 이고 A 가 닫혔으면 t 가 몇인가"를 본다.
# scripts/check_pstar_general.g 가 만드는 닫힌 A 마다, A 의 부분군 켤레류 K 가운데 (0 이 아닌 고정 벡터 없음, N_A(K) = K, 닫힘)인 것을 모아
#   IntermediateSubgroups(A, K) 로 K 와 A 사이의 부분군을 모두 구하고 그 가운데 닫힌 것의 극소원소(A 가 닫힌 중간군이 없으면 A 자신)를 덮개로 센다.
#   지수 |A : K| 가 IDXMAX 를 넘으면 건너뛴다(줄에 "생략"). 닫힘은 H 의 궤도를 하나씩 제자리에 두는 A 의 원소 전체가 H 인가로 가린다(A 가 닫혔으므로 GL(m,2) 안의 닫힘과 같다).
# 줄 "COVER 이름 |A|=.. |K|=.. k=.. 지수=.. 중간군 .. 닫힌 중간군 .. 덮개 t개 위수 [..] δ [..] Σ2^-δ=.."  (k 는 Ω 위의 K-궤도 수, δ = k - (H-궤도 수), 덮개마다 하나).
# 끝에 "# COVER 합계 ...": 덮개 수 t 의 분포. t >= 3 인 K 는 줄 "COVER3 ..." 를 더 적는다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c 'MM := 5; ASIZE := 330000; Read("scripts/check_pstar_covers.g");' < /dev/null
# 한계: scripts/check_pstar_general.g 와 같다(닫힌 A 의 나열은 m = 5 에서 전수이고 m = 6 은 표본). 지수가 IDXMAX 보다 큰 K 는 건너뛴다.
if not IsBound(IDXMAX) then IDXMAX := 4000; fi;
nCov := 0; nCovSkip := 0; covHist := [];
ClosedInA := function(A, H)
  local S2, o;
  S2 := A;
  for o in Orbits(H, Om) do S2 := Stabilizer(S2, Set(o), OnSets); od;
  return Size(S2) = Size(H);
end;
CoverTest := function(A, tag)
  local cc, c, K, orbsK, S, o, inter, closedL, cl, covers, idx, t, dl, H, sumInv;
  cc := ConjugacyClassesSubgroups(A);
  for c in cc do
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
      nCovSkip := nCovSkip + 1;
      Print("COVER ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 지수=", idx, " 생략\n");
      continue;
    fi;
    inter := IntermediateSubgroups(A, K).subgroups;
    closedL := Filtered(inter, H -> ClosedInA(A, H));
    cl := Concatenation(closedL, [A]);
    covers := Filtered(cl, H1 -> not ForAny(cl, H2 -> Size(H2) < Size(H1) and IsSubgroup(H1, H2)));
    t := Length(covers);
    dl := List(covers, H -> Length(orbsK) - Length(Orbits(H, Om)));
    sumInv := Sum(dl, d -> 1 / 2^d);
    nCov := nCov + 1;
    if not IsBound(covHist[t]) then covHist[t] := 0; fi;
    covHist[t] := covHist[t] + 1;
    Print("COVER ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 지수=", idx, " 중간군 ", Length(inter), " 닫힌 중간군 ", Length(closedL),
          " 덮개 ", t, "개 위수 ", List(covers, Size), " δ ", dl, " Σ2^-δ=", sumInv, "\n");
    if t >= 3 then
      Print("COVER3 ", tag, " |A|=", Size(A), " |K|=", Size(K), " 궤도 ", List(orbsK, Length), " 덮개 위수 ", List(covers, Size), "\n");
    fi;
  od;
  return [Length(cc), nCov];
end;
TESTFUNC := CoverTest;
# NOREAD 가 있으면 함수만 정의하고 끝낸다(다른 스크립트가 이어서 읽는다)
if not IsBound(NOREAD) then
  NOQUIT := true;
  Read("scripts/check_pstar_general.g");
  Print("# COVER 합계: K ", nCov, "개(지수가 커서 건너뜀 ", nCovSkip, "개), 덮개 수 t 의 분포 ", List(Filtered([1..Length(covHist)], i -> IsBound(covHist[i])), i -> [i, covHist[i]]), "\n");
  QUIT_GAP(0);
fi;
