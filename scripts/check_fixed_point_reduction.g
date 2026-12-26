# scripts/check_fixed_point_reduction.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (14): K ≤ Γ = V ⋊ A 가 고정점 p 를 하나만 가지면 다음 둘이 같다는 명제를 검산한다.
#   (가) K 가 나타난다: K-불변 U 로 Stab_Γ(U) = K 인 것이 있다(저장소의 AppearsPair, 정의 그대로).
#   (나) K-궤도들의 합집합 W ⊆ X \ {p} 로 Stab_{Γ_p}(W) = K 인 것이 있다(Γ_p 는 p 의 안정화군, 곧 A 와 켤레; W = 공집합도 허용).
# 증명(노트): (가)⇒(나) W := U \ {p}, Stab_{Γ_p}(W) = Stab_Γ(U) ∩ Γ_p = K. (나)⇒(가) |U| 가 홀수가 되게 U ∈ {W, W ∪ {p}} 를 잡으면
#   무게중심 b(U) 는 K 의 고정점이라 p 이고, Stab_Γ(U) ≤ Γ_p 이므로 Stab_Γ(U) = Stab_{Γ_p}(W) = K.
# 이 스크립트는 K 가 닫혔는지, A 가 닫혔는지, D = 1 인지를 가리지 않고 K ∩ V = 1 인 모든 Γ-켤레류 K(고정점이 하나뿐인 것)에서 두 판정을 견준다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'M := 3; CMIN := 1; CMAX := 100000; AMAX := 100000; Read("scripts/check_fixed_point_reduction.g");' < /dev/null
#   AMAX 는 |A| 의 상한(기본 제한 없음). 줄 "FPR M=.. class=.. |A|=.. |K|=.. k=.. 가=.. 나=.." 은 두 판정이 다를 때만 적고, 류마다 "# 류 .. 끝 (..)" 과 마지막에 합계를 적는다.
# 한계: m = 3 은 전부, m = 4 는 AMAX 이하인 류만 돌렸다(기록은 노트 참조).
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
Read("scripts/type_driven_absent.g");
Read("scripts/analyze_two_group_absent.g");
if not IsBound(M) then M := 3; fi;
if not IsBound(CMIN) then CMIN := 1; fi;
if not IsBound(CMAX) then CMAX := 100000; fi;
if not IsBound(AMAX) then AMAX := 10^9; fi;
G := GroupsOfM(M);
n2 := 2^M;
ccP := ConjugacyClassesSubgroups(G.P);
Print("# M=", M, " GL(m,2) 의 부분군 류 ", Length(ccP), "개\n");
nK := 0; nBad := 0; nPres := 0; nAbs := 0;
for ci in [1..Length(ccP)] do
  if ci < CMIN or ci > CMAX then continue; fi;
  if IsBound(CLIST) and not ci in CLIST then continue; fi;
  A := Representative(ccP[ci]);
  if Size(A) > AMAX then continue; fi;
  Gam := ClosureGroup(G.V, A);
  Ks := KListOfA(n2, Gam, G.V, A);
  cnt := 0;
  for K in Ks do
    orbsK := OrbSets(K, n2);
    fixed := Filtered(orbsK, o -> Length(o) = 1);
    if Length(fixed) <> 1 then continue; fi;
    p := fixed[1][1];
    Gp := Stabilizer(Gam, p);
    others := Filtered(orbsK, o -> Length(o) > 1);
    kk := Length(others);
    # (가) 정의 그대로. K = Γ_p 이면 U = {p} 가 되어 나타난다(AppearsPair 가 첫 궤도를 뺀 쪽만 훑으므로 따로 처리한다).
    if Size(K) = Size(Gam) then pres := false; else
      if Length(orbsK) < 2 then pres := false; else pres := AppearsPair(Gam, K, orbsK); fi;
    fi;
    # (나) K-궤도 합집합 W (X \ {p} 안, 공집합 포함)
    pres2 := false;
    for mask in [0..2^kk - 1] do
      W := [];
      for i in [1..kk] do
        if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, others[i]); fi;
      od;
      if Size(Stabilizer(Gp, Set(W), OnSets)) = Size(K) then pres2 := true; break; fi;
    od;
    nK := nK + 1; cnt := cnt + 1;
    if pres then nPres := nPres + 1; else nAbs := nAbs + 1; fi;
    if pres <> pres2 then
      nBad := nBad + 1;
      Print("FPR M=", M, " class=", ci, " |A|=", Size(A), " |K|=", Size(K), " k=", Length(orbsK), " 가=", pres, " 나=", pres2, "\n");
    fi;
  od;
  Print("# 류 ", ci, " |A|=", Size(A), " 끝 (고정점이 하나뿐인 K ", cnt, "개)\n");
od;
Print("# 합계 M=", M, ": 고정점이 하나뿐인 K ", nK, "개 (나타남 ", nPres, ", 안 나타남 ", nAbs, "), 두 판정이 다른 경우 ", nBad, "개\n");
QUIT;
