# scripts/check_pstar_mobius.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_pstar_covers.g 와 같은 (A, K)(명제 P*의 가정: 닫힌 A, K 닫힘, 0이 아닌 고정 벡터 없음, N_A(K) = K)마다
# K 와 A 사이의 닫힌 군들의 격자 L 의 뫼비우스 함수 μ(K, A) 를 구하고(노트 3절 "일반 n (7)" (파)의 (15), 명제 Z(b)),
# f(K) = #{W ⊆ Ω : Stab_A(W) = K} 의 공식값 Σ_H μ(K, H) 2^(k_H) (H 는 L 의 원소, k_H 는 Ω 위의 H-궤도 수)를 구한다.
# K-궤도 수 k 가 KBRUTE 이하이면 f(K) 를 K-궤도의 모든 합집합에 대한 집합 안정화군으로 직접 세어 공식과 견준다.
# 줄 "MOBIUS 이름 |A|=.. |K|=.. k=.. 격자 ..개 μ(K,A)=.. 홀수=true|false f공식=.. f직접=..|- 일치=true|false|-|", 끝에 "# MOBIUS 합계".
# 명제 Z(b): f(K) ≡ μ(K, A) 2^(k_A) (mod 2^(k_A + 1)) 이므로 μ(K, A) 가 홀수이면 f(K) > 0 이다(스크립트가 이 합동도 단언한다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c 'MM := 5; ASIZE := 330000; SMAXT := 15; Read("scripts/check_pstar_mobius.g");' < /dev/null
#   m = 6 의 기하적인 A1: gap -q -o 5g -c 'NOREAD := true; NOQUIT := true; A1CAP := 60000; Read("scripts/check_pstar_mobius.g"); Read("scripts/check_pstar_m6_geometric.g"); Print(...); QUIT_GAP(0);' < /dev/null
# 한계: scripts/check_pstar_general.g 와 같다(닫힌 A 의 나열은 m = 5 에서 전수이고 m = 6 은 표본). 지수가 IDXMAX 보다 큰 K 는 건너뛴다.
if not IsBound(IDXMAX) then IDXMAX := 4000; fi;
if not IsBound(KBRUTE) then KBRUTE := 10; fi;
nMob := 0; nMobSkip := 0; nMobOdd := 0; nMobBrute := 0; nMobBad := 0; nMobCong := 0;
ClosedInA := function(A, H)
  local S2, o;
  S2 := A;
  for o in Orbits(H, Om) do S2 := Stabilizer(S2, Set(o), OnSets); od;
  return Size(S2) = Size(H);
end;
MobiusTest := function(A, tag)
  local cc, c, K, orbsK, S, o, idx, inter, closedL, P, sz, mu, i, j, kH, f, last, k, mask, W, cnt, direct, ok, odd;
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
      nMobSkip := nMobSkip + 1;
      Print("MOBIUS ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 지수=", idx, " 생략\n");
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
    odd := IsOddInt(mu[last]);
    nMob := nMob + 1;
    if odd then nMobOdd := nMobOdd + 1; fi;
    if (f - mu[last] * 2^kH[last]) mod 2^(kH[last] + 1) <> 0 then nMobCong := nMobCong + 1; Print("MOBIUS_CONG_FAIL ", tag, "\n"); fi;
    direct := "-"; ok := "-";
    if k <= KBRUTE then
      cnt := 0;
      for mask in [0..2^k - 1] do
        W := Set(Concatenation(List(Filtered([1..k], i -> (QuoInt(mask, 2^(i-1)) mod 2) = 1), i -> orbsK[i])));
        if Size(Stabilizer(A, W, OnSets)) = Size(K) then cnt := cnt + 1; fi;
      od;
      direct := cnt; ok := (cnt = f);
      nMobBrute := nMobBrute + 1;
      if not ok then nMobBad := nMobBad + 1; fi;
    fi;
    Print("MOBIUS ", tag, " |A|=", Size(A), " |K|=", Size(K), " k=", k, " 격자 ", last, "개 μ(K,A)=", mu[last], " 홀수=", odd, " f공식=", f, " f직접=", direct, " 일치=", ok, "\n");
  od;
  return [Length(cc), nMob];
end;
TESTFUNC := MobiusTest;
# NOREAD 가 있으면 함수만 정의하고 끝낸다(다른 스크립트, 예: scripts/check_pstar_m6_geometric.g 가 이어서 읽는다)
if not IsBound(NOREAD) then
  NOQUIT := true;
  Read("scripts/check_pstar_general.g");
  Print("# MOBIUS 합계: K ", nMob, "개(지수가 커서 건너뜀 ", nMobSkip, "개), μ(K,A) 홀수 ", nMobOdd, "개, 합동 위반 ", nMobCong, "개, 직접 센 ", nMobBrute, "개 가운데 공식과 어긋난 것 ", nMobBad, "개\n");
  QUIT_GAP(0);
fi;
