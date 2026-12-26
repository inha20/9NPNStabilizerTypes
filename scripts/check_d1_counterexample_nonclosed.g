# scripts/check_d1_counterexample_nonclosed.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (8): m = 4 에서 A 가 닫히지 않았을 때 D = 1 인데 안 나타나는 닫힌 K 의 정의대로의 점검.
# 대상 A: GL(4,2) 의 극대부분군 A_7(위수 2,520)과 위수 360 인 부분군 류 둘(비영벡터 15개 위에 이행적인 A_6 꼴이 하나; 류 번호는 세션마다 다를 수 있다).
# 세 A 모두 비영벡터에 이행적이지만 GL(4,2) 가 아니므로 닫히지 않았다(닫힌 이행군은 GL(m,2) 뿐).
# 각 A 에서 Γ = V ⋊ A 의 부분군 류 K(K ∩ V = 1, K != 1, K-궤도 수 k <= 4)마다 점검한다.
#   닫힘: K-궤도를 모두 제자리에 두는 Γ 의 원소 전체의 위수가 |K| 인가. D = 1: N_Γ(K) = K. 나타남: K-궤도의 진부분 합집합 U 가운데 |Stab_Γ(U)| = |K| 인 것.
# D = 1 이고 안 나타나는 K 마다 적는 것: |K|, IdGroup(K), K-궤도 크기, K 의 고정점 수, 진부분 합집합마다 |Stab_Γ(U)|(보수는 같은 군이라 한쪽만),
#   K 의 덮개(Γ 안에서 K 바로 위의 부분군)의 위수와 궤도 크기, K 의 AGL(4,2) 안의 닫힘 K^ 의 위수, K^ ∩ V 의 위수, K^ 가 Γ 안에 드는지, N_AGL(4,2)(K^) 의 위수,
#   그리고 노트 (파)의 명제 V(e)의 필요조건(N1), (N2)를 재는 수: K 의 선형부분의 궤도를 모두 제자리에 두는 GL(4,2) 의 원소 전체 Cl 의 위수와 K^ 의 선형부분 ∩ Cl, N_AGL(K) 의 선형부분 ∩ Cl 의 위수.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'Read("scripts/check_d1_counterexample_nonclosed.g");' < /dev/null
#   선택: DATAFILE := "typedata_m4.g"; 를 먼저 주면(자료 파일은 scripts/dump_to_gap_data.py 가 만드는 생성 파일이라 저장소에 없다) K^ 가 자료 번호 695 의 K 와
#   AGL(4,2) 안에서 켤레인지도 적는다.
# 시간: 코어 하나에서 전체 약 10초(A_7 이 가장 오래 걸린다).
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
MUREPS := [];
Read("scripts/type_driven_absent.g");
m := 4; n := 2^m;
G := GroupsOfM(m);
P := G.P; V := G.V;
AGLf := ClosureGroup(V, P);
Print("|GL(4,2)| = ", Size(P), ", |V| = ", Size(V), ", |AGL(4,2)| = ", Size(AGLf), "\n");
maxs := MaximalSubgroupClassReps(P);
A7 := First(maxs, H -> Size(H) = 2520);
ccs360 := Filtered(ConjugacyClassesSubgroups(P), c -> Size(Representative(c)) = 360);
K695 := fail;
if IsBound(DATAFILE) then
  Read(DATAFILE);
  K695 := Group(List(First(TYPEDATA, x -> x.i = 695).kg, PermList), ());
fi;
ClosureOfA := function(A)
  local T, o;
  T := P;
  for o in Orbits(A, [2..n]) do T := Stabilizer(T, Set(o), OnSets); od;
  return T;
end;
CoversOf := function(Gam, K)
  local I, subs, incl, res, i;
  I := IntermediateSubgroups(Gam, K);
  subs := I.subgroups;
  incl := I.inclusions;
  res := [];
  for i in [1..Length(subs)] do
    if [0, i] in incl then Add(res, subs[i]); fi;
  od;
  return res;
end;
Analyze := function(A, label)
  local Gam, c, K, orbs, k, S, i, N, pres, Us, U, stabs, covers, H, Kh, Nh, fp, ncl;
  Gam := ClosureGroup(V, A);
  Print("== ", label, " |A|=", Size(A), " A-궤도(비영벡터) ", List(Orbits(A, [2..n]), Length), " |A 의 닫힘|=", Size(ClosureOfA(A)), " |Γ|=", Size(Gam), "\n");
  ncl := 0;
  for c in ConjugacyClassesSubgroups(Gam) do
    K := Representative(c);
    if Size(K) = 1 or Size(Intersection(K, V)) <> 1 then continue; fi;
    orbs := Set(List(Orbits(K, [1..n]), Set));
    k := Length(orbs);
    if k > 4 or k < 2 then continue; fi;
    S := Gam;
    for i in orbs do S := Stabilizer(S, i, OnSets); od;
    if Size(S) <> Size(K) then continue; fi;
    if Size(Normalizer(Gam, K)) <> Size(K) then continue; fi;
    ncl := ncl + 1;
    Us := Filtered(Combinations([1..k]), x -> x <> [] and Length(x) < k and x[1] = 1);
    stabs := List(Us, x -> Size(Stabilizer(Gam, Union(orbs{x}), OnSets)));
    pres := ForAny(stabs, s -> s = Size(K));
    if pres then continue; fi;
    fp := Number([1..n], x -> ForAll(GeneratorsOfGroup(K), g -> x^g = x));
    Print("  D=1 이고 안 나타남: |K|=", Size(K), " IdGroup ", IdGroup(K), " K-궤도 ", List(orbs, Length), " 고정점 ", fp, "\n");
    Print("     진부분 합집합(첫 궤도를 포함하는 쪽)의 궤도 크기와 |Stab_Γ|: ", List([1..Length(Us)], j -> [List(Us[j], t -> Length(orbs[t])), stabs[j]]), "\n");
    covers := CoversOf(Gam, K);
    Print("     K 의 덮개 ", Length(covers), "개: 위수 ", List(covers, Size), ", 궤도 크기 ", List(covers, H -> SortedList(List(Orbits(H, [1..n]), Length))),
          ", V 와의 교집합 위수 ", List(covers, H -> Size(Intersection(H, V))), "\n");
    Kh := AGLf;
    for i in orbs do Kh := Stabilizer(Kh, i, OnSets); od;
    Nh := Normalizer(AGLf, Kh);
    Print("     K 의 AGL(4,2) 안의 닫힘: 위수 ", Size(Kh), " (K 와 같은가 ", Size(Kh) = Size(K), "), K^ ∩ V 위수 ", Size(Intersection(Kh, V)), ", K^ 가 Γ 안에 드는가 ", IsSubgroup(Gam, Kh),
          ", |N_AGL(K^)| = ", Size(Nh), ", K^ 의 궤도 ", List(Orbits(Kh, [1..n]), Length), "\n");
    if K695 <> fail then
      Print("     K^ 가 자료 번호 695(위수 ", Size(K695), ")의 K 와 AGL(4,2) 안에서 켤레인가: ", RepresentativeAction(AGLf, Kh, K695) <> fail, "\n");
    fi;
    # 선형부분: g(x) = L x + g(0) 이므로 L = g 다음에 g(0) 만큼 평행이동
    LinPart := function(g) return g * Permutation(G.vs[1^g], G.vs, function(v, w) return v + w; end); end;
    Kbar := Group(List(GeneratorsOfGroup(K), LinPart));
    Khbar := Group(List(GeneratorsOfGroup(Kh), LinPart));
    NKbar := Group(List(GeneratorsOfGroup(Normalizer(AGLf, K)), LinPart));
    Cl := P;
    for i in Orbits(Kbar, [2..n]) do Cl := Stabilizer(Cl, Set(i), OnSets); od;
    Print("     선형부분: |K 의 선형부분| = ", Size(Kbar), ", |Cl(K 의 선형부분)| = ", Size(Cl), " (K 의 선형부분 궤도 ", List(Orbits(Kbar, [2..n]), Length), "), |K^ 의 선형부분 ∩ Cl| = ", Size(Intersection(Khbar, Cl)),
          ", |N_AGL(K) 의 선형부분 ∩ Cl| = ", Size(Intersection(NKbar, Cl)), "  (닫힌 A 가 K 를 품으려면 Cl <= A 이고 앞의 둘이 |K 의 선형부분| 과 같아야 한다)\n");
  od;
  Print("  (D=1 인 닫힌 K, k <= 4, K != 1 의 류 수: 안 나타나는 것은 위에 적었다) 점검한 류 ", ncl, "\n");
end;
Analyze(A7, "A_7");
for c in ccs360 do Analyze(Representative(c), "위수 360 류"); od;
QUIT;
