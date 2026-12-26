# scripts/inspect_diamond_types.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 유형 TARGETS(TYPEDATA 의 번호 i; 노트 (파)의 665, 675, 685)마다 K-궤도 크기, 정칙 D-색칠 chi0, S = Stab_Γ(chi0), K 와 S 사이의 닫힌 군과 닫힌 덮개의 크기, K-궤도마다 |Stab_S(o)|와 그 o 를 제자리에 두는 덮개의 번호를 적는다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'TARGETS := [665, 675, 685]; Read("scripts/inspect_diamond_types.g");' < /dev/null   (DATAFILE 기본값 typedata_m4.g)
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(DATAFILE) then DATAFILE := "typedata_m4.g"; fi;
Read(DATAFILE);
Read("scripts/check_unique_cover_common.g");
When := function(c, a, b) if c then return a; else return b; fi; end;
for ii in TARGETS do
  r := TYPEDATA[ii + 1];
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  K := Subgroup(G, List(r.kg, PermList));
  ksz := Size(K);
  N := Normalizer(G, K);
  orbs := Set(List(Orbits(K, [1..n]), Set));
  k := Length(orbs);
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  Print("== type ", ii, " m=", r.m, " |G|=", Size(G), " |K|=", ksz, " |N|=", Size(N), " |Nt|=", Size(Nt), " k=", k, " D=", r.D, " c=", r.c, "\n");
  Print("   K-orbit sizes: ", List(orbs, Length), "  Nt-orbits on K-orbits: ", List(Orbits(Nt, [1..k]), Length), "\n");
  d := r.D;
  RR := RegularReps(Nt, k, d);
  for chi in RR.reps do
    S := StabOfColoring(G, orbs, chi, ksz);
    Print("  chi=", chi, " |S|=", Size(S), " S-orbits on X: ", List(Orbits(S, [1..n]), Length), "\n");
    inter := IntermediateSubgroups(S, K);
    closed := Filtered(inter.subgroups, H -> Size(ClosureInS(S, H, n)) = Size(H));
    cl := Concatenation(closed, [S]);
    mins := Filtered(cl, H -> not ForAny(cl, H2 -> Size(H2) < Size(H) and IsSubgroup(H, H2)));
    Print("   #intermediate=", Length(inter.subgroups), " #closedIntermediate=", Length(closed), " sizes(closed)=", List(closed, Size), "\n");
    Print("   minimal closed covers: sizes ", List(mins, Size), "\n");
    for j in [1..k] do
      Jp := Stabilizer(S, orbs[j], OnSets);
      pres := Filtered([1..Length(mins)], t -> IsSubgroup(Jp, mins[t]));
      Print("    o", j, " |o|=", Length(orbs[j]), " chi=", chi[j], " |J|=", Size(Jp), " J=K:", Size(Jp) = ksz, " preserved by covers #", pres, "\n");
    od;
    # S-궤도를 K-궤도 번호의 집합으로 적는다
    Print("   S-orbits(as K-orbit indices): ", List(Orbits(S, [1..n]), O -> Set(List(O, x -> First([1..k], j -> x in orbs[j])))), "\n");
  od;
od;
QUIT;
