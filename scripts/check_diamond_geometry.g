# scripts/check_diamond_geometry.g (서브 에이전트가 쓴 코드를 Claude가 저장소용으로 고쳤고 저자 검토 전이다)
# 마름모 유형 30(m = 3), 665, 675, 685(m = 4)의 기하를 정의에서 다시 확인한다. 노트 3절 "일반 n (7)" (파)의 (16).
#   30, 665: S = PSL(3,2)가 파노 평면(7점)에 작용하고 K는 비플래그(점 p, p를 지나지 않는 직선 l)의 안정자군, 닫힌 덮개는 점 안정자군과 직선 안정자군이다.
#   675: 같은 S, K는 플래그(p가 l 위) 안정자군(D_8)이다. 685: S = S_6 = Sp(4,2), K는 실로 2-부분군이고 덮개는 쌍(duad)의 안정자군과 쌍 셋으로 된 분할(syntheme)의 안정자군이다.
# 줄 "   CHECK 설명: PASS|*** FAIL ***" 가 판정이다(현재 50개 모두 PASS). 설명 문구는 영어이다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g < scripts/check_diamond_geometry.g   (typedata_m4.g가 맨 위 폴더에 있어야 한다)
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
Read("typedata_m4.g");
Read("scripts/check_unique_cover_common.g");
Vec := function(j, m) local b; b := CoefficientsQadic(j - 1, 2); while Length(b) < m do Add(b, 0); od; return b; end;
VS := function(j, m) return Concatenation(List(Vec(j, m), String)); end;
VSet := function(L, m) return List(Set(L), j -> VS(j, m)); end;
VAdd := function(a, b, m) # points a,b -> point index of vector sum
  local va, vb, s, j;
  va := Vec(a, m); vb := Vec(b, m); s := List([1..m], j -> (va[j] + vb[j]) mod 2);
  return 1 + Sum([1..m], j -> s[j] * 2^(j - 1));
end;
IsAffSub := function(Y, m) local a, b, c; return ForAll(Y, a -> ForAll(Y, b -> ForAll(Y, c -> VAdd(VAdd(a, b, m), c, m) in Y))); end;
ChkBool := function(label, b) Print("   CHECK ", label, ": ", When(b, "PASS", "*** FAIL ***"), "\n"); end;

CoversOf := function(S, K, n)
  local inter, closed, cl, mins;
  inter := IntermediateSubgroups(S, K);
  closed := Filtered(inter.subgroups, H -> Size(ClosureInS(S, H, n)) = Size(H));
  cl := Concatenation(closed, [S]);
  mins := Filtered(cl, H -> not ForAny(cl, H2 -> Size(H2) < Size(H) and IsSubgroup(H, H2)));
  return rec(nint := Length(inter.subgroups), ncl := Length(closed), covers := mins, allclosed := closed);
end;

Fano := function(tid, chi, isflag)
  local r, n, m, G, K, ksz, orbs, k, S, ci, H1, H2, sorbs, fixS, P7, P, Pp, f1, f2, e, trans, lines, l3, sub3, Lorb, korbP, p, lne, T, ok, o, J, pt, lstab, Y, col, cls, c, unused, d, K1, K2;
  r := TYPEDATA[tid + 1]; m := r.m; n := 2^m;
  G := Group(List(r.gg, PermList)); K := Subgroup(G, List(r.kg, PermList)); ksz := Size(K);
  orbs := Set(List(Orbits(K, [1..n]), Set)); k := Length(orbs);
  S := StabOfColoring(G, orbs, chi, ksz);
  Print("== type ", tid, ": m=", m, " |Gamma|=", Size(G), " |K|=", ksz, " K=", StructureDescription(K), " |S|=", Size(S), " S=", StructureDescription(S), "\n");
  Print("   K-orbits (as bit-strings, point j <-> bits of j-1, little endian):\n");
  for o in [1..k] do Print("     o", o, " chi=", chi[o], " size ", Length(orbs[o]), ": ", VSet(orbs[o], m), "\n"); od;
  # colour classes
  for c in Set(chi) do Print("   colour class ", c, " = ", VSet(Union(orbs{Filtered([1..k], j -> chi[j] = c)}), m), "  affine subspace? ", IsAffSub(Union(orbs{Filtered([1..k], j -> chi[j] = c)}), m), "\n"); od;
  sorbs := List(Orbits(S, [1..n]), Set);
  Print("   S-orbit sizes: ", List(sorbs, Length), "\n");
  ci := CoversOf(S, K, n);
  Print("   #intermediate subgroups=", ci.nint, " #closed intermediate=", ci.ncl, " covers (orders): ", List(ci.covers, Size), "\n");
  ChkBool("exactly two closed covers, no other intermediate subgroup", Length(ci.covers) = 2 and ci.nint = 2);
  H1 := ci.covers[1]; H2 := ci.covers[2];
  ChkBool("H1 cap H2 = K", Size(Intersection(H1, H2)) = ksz);
  ChkBool("<H1,H2> = S", Size(ClosureGroup(H1, H2)) = Size(S));
  Print("   |H1||H2|/|K| = ", Size(H1) * Size(H2) / ksz, " (< |S| = ", Size(S), ": S is not the product H1H2)\n");
  # S fixes one or two points, one or two 7-orbits
  fixS := Filtered(sorbs, O -> Length(O) = 1);
  P7 := Filtered(sorbs, O -> Length(O) = 7);
  Print("   S-fixed points: ", List(fixS, O -> VS(O[1], m)), "; number of 7-orbits: ", Length(P7), "\n");
  if Length(fixS) = 2 and Length(P7) = 2 then
    f1 := fixS[1][1]; f2 := fixS[2][1];
    e := VAdd(f1, f2, m);
    Print("   fixed points f1=", VS(f1, m), " f2=", VS(f2, m), " e=f1+f2=", VS(e, m), "\n");
    ChkBool("second 7-orbit = first 7-orbit translated by e", Set(List(P7[1], x -> VAdd(x, e, m))) = P7[2]);
  fi;
  for P in P7 do
    Print("   7-orbit ", VSet(P, m), "  (P u {fixed pt} affine subspace? ", List(fixS, O -> IsAffSub(Union(P, O), m)), ")\n");
  od;
  P := P7[1];
  ChkBool("S acts on P as PSL(3,2) (faithful, order 168, 2-transitive)", Size(Action(S, P)) = 168 and Transitivity(Action(S, P), [1..7]) >= 2);
  # lines
  sub3 := Combinations(P, 3);
  Lorb := Filtered(Orbits(S, sub3, OnSets), O -> Length(O) = 7);
  ChkBool("exactly one S-orbit of 7 triples", Length(Lorb) = 1);
  lines := Lorb[1];
  ChkBool("the 7 triples form a Fano plane (every pair of points in exactly one)", ForAll(Combinations(P, 2), pr -> Number(lines, l3 -> IsSubset(l3, pr)) = 1));
  ChkBool("S = full collineation group: Stab_S(line) has order 24 and Stab_S(point) order 24", Size(Stabilizer(S, lines[1], OnSets)) = 24 and Size(Stabilizer(S, P[1])) = 24);
  korbP := Filtered(orbs, o -> IsSubset(P, o));
  Print("   K-orbit sizes inside P: ", List(korbP, Length), "\n");
  if not isflag then
    # antiflag: K-orbits [1,3,3] : p, line, triangle
    p := First(korbP, o -> Length(o) = 1)[1];
    lne := First(korbP, o -> Length(o) = 3 and o in lines);
    T := First(korbP, o -> Length(o) = 3 and not o in lines);
    Print("   K-orbits on the plane: point p=", VS(p, m), "  line l=", VSet(lne, m), "  triangle T=", VSet(T, m), "\n");
    ChkBool("p not on l (antiflag)", not p in lne);
    ChkBool("K = Stab_S(p) cap Stab_S(l)", Group(GeneratorsOfGroup(Intersection(Stabilizer(S, p), Stabilizer(S, lne, OnSets)))) = K);
    ChkBool("T is a triangle (non-collinear)", not T in lines);
    K1 := Stabilizer(S, p); K2 := Stabilizer(S, lne, OnSets);
    ChkBool("covers are exactly {Stab_S(p), Stab_S(l)}", Set([K1, K2]) = Set([H1, H2]));
    ChkBool("Stab_S(T) = K (T good)", Stabilizer(S, T, OnSets) = K);
    ChkBool("T not an orbit of Stab(p) and not an orbit of Stab(l)", Length(Orbit(K1, T[1])) > 3 and Length(Orbit(K2, T[1])) > 3);
    Print("   orbits of Stab(p) on P: ", List(Orbits(K1, P), Length), "; orbits of Stab(l) on P: ", List(Orbits(K2, P), Length), "\n");
  else
    # flag: K-orbits [1,2,4]: p, l minus p, complement of l
    p := First(korbP, o -> Length(o) = 1)[1];
    d := First(korbP, o -> Length(o) = 2);
    T := First(korbP, o -> Length(o) = 4);
    lne := Union([p], d);
    Print("   K-orbits on the plane: p=", VS(p, m), "  l minus p=", VSet(d, m), "  rest=", VSet(T, m), "\n");
    ChkBool("p u (l minus p) is a line", lne in lines);
    ChkBool("K = Stab_S(p) cap Stab_S(l) (flag stabiliser = Sylow 2-subgroup D8)", Group(GeneratorsOfGroup(Intersection(Stabilizer(S, p), Stabilizer(S, lne, OnSets)))) = K);
    K1 := Stabilizer(S, p); K2 := Stabilizer(S, lne, OnSets);
    ChkBool("covers are exactly {Stab_S(p), Stab_S(l)}", Set([K1, K2]) = Set([H1, H2]));
    ChkBool("Stab_S(l minus p) = K (good orbit = the 2-set l minus p)", Stabilizer(S, d, OnSets) = K);
    ChkBool("l minus p not an orbit of Stab(p) and not an orbit of Stab(l)", Length(Orbit(K1, d[1])) > 2 and Length(Orbit(K2, d[1])) > 2);
    Print("   orbits of Stab(p) on P: ", List(Orbits(K1, P), Length), "; orbits of Stab(l) on P: ", List(Orbits(K2, P), Length), "\n");
  fi;
  # which K-orbits are merged / good, over all of X
  for o in [1..k] do
    J := Stabilizer(S, orbs[o], OnSets);
    Print("   o", o, " size ", Length(orbs[o]), " |J|=", Size(J), When(Size(J) = ksz, "  GOOD", ""), "  H1-orbit? ", IsSubgroup(J, H1), " H2-orbit? ", IsSubgroup(J, H2), "\n");
  od;
end;

S6geom := function(tid, chi)
  local r, n, m, G, K, ksz, orbs, k, S, ci, H1, H2, sorbs, P6, P10, hom, Sg, Kg, H1g, H2g, pts6, d, blocks, bis, y, Sy, bl, o, J, pt, imgs, bisOf, Kor10, i, V;
  r := TYPEDATA[tid + 1]; m := r.m; n := 2^m;
  G := Group(List(r.gg, PermList)); K := Subgroup(G, List(r.kg, PermList)); ksz := Size(K);
  orbs := Set(List(Orbits(K, [1..n]), Set)); k := Length(orbs);
  S := StabOfColoring(G, orbs, chi, ksz);
  sorbs := List(Orbits(S, [1..n]), Set);
  Print("== type ", tid, " chi=", chi, ": m=", m, " |Gamma|=", Size(G), " |K|=", ksz, " K=", StructureDescription(K), " |S|=", Size(S), " S-orbit sizes ", List(sorbs, Length), "\n");
  ChkBool("|S| = 720, orbits 6 and 10", Size(S) = 720 and Set(List(sorbs, Length)) = [6, 10]);
  V := Socle(G);
  ChkBool("V = Socle(Gamma) is elementary abelian of order 16, S cap V = 1, and S has no fixed point on X", Size(V) = 16 and IsElementaryAbelian(V) and Size(Intersection(S, V)) = 1 and ForAll(sorbs, O -> Length(O) > 1));
  P6 := First(sorbs, O -> Length(O) = 6); P10 := First(sorbs, O -> Length(O) = 10);
  hom := ActionHomomorphism(S, P6);
  ChkBool("S acts faithfully on the 6-orbit as the full symmetric group S_6 (natural action on the 6 points)", Size(Image(hom)) = 720 and IsSymmetricGroup(Image(hom)) );
  ci := CoversOf(S, K, n);
  ChkBool("exactly two closed covers, no other intermediate subgroup", Length(ci.covers) = 2 and ci.nint = 2);
  H1 := ci.covers[1]; H2 := ci.covers[2];
  Print("   |H1|, |H2| = ", Size(H1), ", ", Size(H2), "; |K| = 16 = |Sylow 2-subgroup of S_6| ", Size(K) = 16, "\n");
  # in the natural labelling of the 6-orbit
  Print("   K-orbits on the 6 points: ", List(Orbits(Image(hom, K), [1..6]), Length), "\n");
  for o in [H1, H2] do
    Print("   cover of order ", Size(o), ": orbits on the 6 points ", List(Orbits(Image(hom, o), [1..6]), Length));
        bl := Filtered(Set(List(Orbits(Image(hom, o), [1..6]), Length)), x -> true);
    Print(";  structure ", StructureDescription(Image(hom, o)), "\n");
  od;
  # decide which cover is the duad stabiliser (intransitive, orbits 2+4) and which the syntheme stabiliser (transitive, 3 blocks of size 2)
  Kg := Image(hom, K);
  d := First(Orbits(Kg, [1..6]), O -> Length(O) = 2);
  Print("   duad d = the K-orbit of size 2 on the 6 points: ", d, "\n");
  for o in [H1, H2] do
    Sg := Image(hom, o);
    if Length(Orbits(Sg, [1..6])) = 2 then
      Print("   cover of order ", Size(o), " = stabiliser of the duad d (S_4 x S_2): ", Sg = Stabilizer(SymmetricGroup(6), d, OnSets), "\n");
    else
      # transitive: the unique block system with blocks of size 2 containing d
            bl := Filtered(List(Orbits(Sg, Combinations([1..6], 2), OnSets)), O -> Length(O) = 3);
      Print("   cover of order ", Size(o), ": transitive on 6 points; orbit(s) of size 3 on duads: ", bl, " ; d in such an orbit: ", ForAny(bl, O -> d in O), "\n");
      if Length(bl) >= 1 then
        bl := First(bl, O -> d in O);
        Print("     it is the stabiliser of the syntheme ", bl, " (3 disjoint duads) = S_2 wr S_3: ", Sg = Stabilizer(SymmetricGroup(6), bl, OnSetsSets), "\n");
      fi;
    fi;
  od;
  # 10-orbit = bisections
  bisOf := function(y) local Sy, H, bk; Sy := Image(hom, Stabilizer(S, y)); bk := Filtered(Orbits(Sy, Combinations([1..6], 3), OnSets), O -> Length(O) = 2 and Union(O) = [1..6] and Intersection(O[1], O[2]) = []); return List(bk, O -> Set(O)); end;
  bis := List(P10, y -> bisOf(y));
  ChkBool("every point of the 10-orbit has stabiliser (order 72) preserving exactly one 3|3 bisection, giving a bijection onto the 10 bisections", ForAll(P10, y -> Size(Stabilizer(S, y)) = 72) and ForAll(bis, b -> Length(b) = 1) and Length(Set(List(bis, b -> b[1]))) = 10);
  for o in [1..k] do
    J := Stabilizer(S, orbs[o], OnSets);
    Print("   o", o, " size ", Length(orbs[o]), " in ", When(IsSubset(P6, orbs[o]), "6-orbit", "10-orbit"), " |J|=", Size(J), When(Size(J) = ksz, "  GOOD", ""), "  H1-orbit? ", IsSubgroup(J, H1), " H2-orbit? ", IsSubgroup(J, H2), "\n");
  od;
  # good orbit: describe the bisections
  for o in [1..k] do
    if Size(Stabilizer(S, orbs[o], OnSets)) = ksz then
      Print("   good orbit o", o, " = bisections ", List(orbs[o], y -> bisOf(y)[1]), "\n");
      Print("   (with the duad d =", d, ")\n");
    fi;
  od;
end;

for spec in [[30, [2,1,1,1], false], [665, [2,2,1,1,2,1,2,1], false], [675, [2,1,2,2,1,1,2,1], true]] do
  Fano(spec[1], spec[2], spec[3]);
od;
S6geom(685, [2,1,2,2,1]);
S6geom(685, [2,1,1,2,1]);
QUIT;
