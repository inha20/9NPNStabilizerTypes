# scripts/check_closure_conditions.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 명제 V(b)–(e)의 점검. GL(m,2)의 닫힌 부분군 류 A 마다, Γ = V ⋊ A 에서 닫힌 K (K != 1, K 의 궤도 수 >= 2)
# 전체(K ∩ V = 1 인 K 의 류; 목록은 analyze_two_group_absent.g 의 KListOfA 가 만든다)에서 다음을 센다.
#   (b) K 의 AGL(m,2) 안의 닫힘 K^ 에 대해 K^ ∩ Γ = K 인가.
#   (c) K 가 고정점을 가지면 K^ = K 인가.
#   (d) K 가 AGL(m,2) 안에서 2-닫혔는가(K 의 2-닫힘 ∩ AGL(m,2) = K).
#   (N0) Cl(K 의 선형부분) <= A 인가.   (N1) (K^ 의 선형부분) ∩ Cl 의 위수가 |K 의 선형부분| 과 같은가.
#   (N2) N_Γ(K) = K 인 K 에서만: (N_AGL(K) 의 선형부분) ∩ Cl 의 위수가 |K 의 선형부분| 과 같은가.
#   여기서 Cl(L) 은 군 L 의 궤도(비영벡터 위)를 모두 제자리에 두는 GL(m,2) 의 원소 전체이다.
# 이 조건들은 A 가 닫혔을 때에만 성립한다고 명제 V 가 말하므로 A 는 닫힌 류만 본다(닫힌 A: GL(m,2) 에서 비영벡터 위의 A-궤도를 모두 제자리에 두는 원소 전체가 A).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'M := 3; Read("scripts/check_closure_conditions.g");' < /dev/null
#   M := 4 도 같다. CMIN, CMAX 는 GL(m,2) 의 부분군 류 번호 범위(기본은 전부). 저장소의 type_driven_absent.g, analyze_two_group_absent.g 를 읽는다.
# 출력: 류마다 "# 류 .. |A|=.. 닫힌 K ..개 ... 위반 ..", 위반이 있으면 줄 "위반 ..."; 끝에 합계.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
MUREPS := [];
Read("scripts/type_driven_absent.g");
Read("scripts/analyze_two_group_absent.g");
if not IsBound(M) then M := 3; fi;
if not IsBound(CMIN) then CMIN := 1; fi;
if not IsBound(CMAX) then CMAX := 100000; fi;
G := GroupsOfM(M);
n2 := 2^M;
P := G.P; V := G.V;
AGLf := ClosureGroup(V, P);
ClosureIn := function(G0, K)
  local T, o;
  T := G0;
  for o in Orbits(K, [1..n2]) do
    if Length(o) < n2 then T := Stabilizer(T, Set(o), OnSets); fi;
  od;
  return T;
end;
# g(x) = L x + g(0) 이므로 선형부분 L 은 g 다음에 g(0)의 평행이동을 되돌린 것
LinPart := function(g) return g * Permutation(G.vs[1^g], G.vs, function(v, w) return v + w; end); end;
LinGroup := function(H) return Group(List(GeneratorsOfGroup(H), LinPart), ()); end;
ClOf := function(Lbar)
  local T, o;
  T := P;
  for o in Orbits(Lbar, [2..n2]) do T := Stabilizer(T, Set(o), OnSets); od;
  return T;
end;
# K 의 2-닫힘 ∩ AGL(m,2) 의 위수: AGL(m,2) 가 순서쌍 위에 일으키는 순열군에서 K 의 쌍궤도(순서쌍 위의 궤도)를 하나씩 제자리에 두는 원소 전체의 위수
# (AGL 은 순서쌍 위에서 충실하므로 위수가 같다). TwoClosure 는 이행군에만 쓸 수 있어 쓰지 않았다.
homAGL := ActionHomomorphism(AGLf, [1..n2^2], function(i, g)
  return (n2 * (QuoInt(i - 1, n2) + 1)^g) - n2 + ((i - 1) mod n2 + 1)^g; end);
imAGL := Image(homAGL);
TwoClSize := function(K)
  local hK, T, o, orbs;
  hK := Image(homAGL, K);
  T := imAGL;
  orbs := ShallowCopy(Orbits(hK, [1..n2^2]));
  SortBy(orbs, o -> -Length(o));
  for o in orbs do
    if Size(T) = Size(K) then break; fi;
    if Length(o) < n2^2 then T := Stabilizer(T, Set(o), OnSets); fi;
  od;
  return Size(T);
end;
ccP := ConjugacyClassesSubgroups(P);
Print("# M=", M, " GL(m,2) 의 부분군 류 ", Length(ccP), "개\n");
tot := rec(classes := 0, K := 0, b := 0, c := 0, cTested := 0, d := 0, N0 := 0, N1 := 0, N2 := 0, N2Tested := 0, viol := 0);
for ci in [1..Length(ccP)] do
  if ci < CMIN or ci > CMAX then continue; fi;
  A := Representative(ccP[ci]);
  if Size(ClosureIn(P, A)) <> Size(A) then continue; fi;
  Gam := ClosureGroup(V, A);
  Ks := KListOfA(n2, Gam, G.V, A);
  cnt := rec(K := 0, b := 0, c := 0, cTested := 0, d := 0, N0 := 0, N1 := 0, N2 := 0, N2Tested := 0, viol := 0);
  for K in Ks do
    if Size(K) = 1 then continue; fi;
    orbsK := OrbSets(K, n2);
    if Length(orbsK) < 2 then continue; fi;
    if not ClosedInGroup(Gam, K, orbsK) then continue; fi;
    cnt.K := cnt.K + 1;
    Kh := ClosureIn(AGLf, K);
    Kbar := LinGroup(K);
    Cl := ClOf(Kbar);
    okb := Size(Intersection(Kh, Gam)) = Size(K);
    if okb then cnt.b := cnt.b + 1; fi;
    fp := ForAny(orbsK, o -> Length(o) = 1);
    okc := true;
    if fp then cnt.cTested := cnt.cTested + 1; okc := (Size(Kh) = Size(K)); if okc then cnt.c := cnt.c + 1; fi; fi;
    okd := TwoClSize(K) = Size(K);
    if okd then cnt.d := cnt.d + 1; fi;
    ok0 := IsSubgroup(A, Cl);
    if ok0 then cnt.N0 := cnt.N0 + 1; fi;
    ok1 := Size(Intersection(LinGroup(Kh), Cl)) = Size(Kbar);
    if ok1 then cnt.N1 := cnt.N1 + 1; fi;
    ok2 := true;
    if Size(Normalizer(Gam, K)) = Size(K) then
      cnt.N2Tested := cnt.N2Tested + 1;
      ok2 := Size(Intersection(LinGroup(Normalizer(AGLf, K)), Cl)) = Size(Kbar);
      if ok2 then cnt.N2 := cnt.N2 + 1; fi;
    fi;
    if not (okb and okc and okd and ok0 and ok1 and ok2) then
      cnt.viol := cnt.viol + 1;
      Print("위반 M=", M, " class=", ci, " |A|=", Size(A), " |K|=", Size(K), " 궤도 ", List(orbsK, Length), " b=", okb, " c=", okc, " d=", okd, " N0=", ok0, " N1=", ok1, " N2=", ok2, "\n");
    fi;
  od;
  Print("# 류 ", ci, " |A|=", Size(A), " 닫힌 K ", cnt.K, "개: (b) ", cnt.b, ", (c) ", cnt.c, "/", cnt.cTested, ", (d) ", cnt.d, ", (N0) ", cnt.N0, ", (N1) ", cnt.N1, ", (N2) ", cnt.N2, "/", cnt.N2Tested, "; 위반 ", cnt.viol, "\n");
  tot.classes := tot.classes + 1;
  for f in ["K", "b", "c", "cTested", "d", "N0", "N1", "N2", "N2Tested", "viol"] do tot.(f) := tot.(f) + cnt.(f); od;
od;
Print("# 합계 M=", M, ": 닫힌 A 의 류 ", tot.classes, "개, 닫힌 K ", tot.K, "개; (b) ", tot.b, ", (c) ", tot.c, "/", tot.cTested, ", (d) ", tot.d, ", (N0) ", tot.N0, ", (N1) ", tot.N1, ", (N2) ", tot.N2, "/", tot.N2Tested, "; 위반 ", tot.viol, "\n");
QUIT;
