# scripts/verify_closed_list.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(b,2)의 닫힌 부분군 켤레류의 목록(CLASSFILE의 CLASSGENS와 G 자신)이 완전한지 확인한다. 노트 3절 (23)의 보조정리 LN, DS에 따른 판정이다.
# 판정: 목록의 류 H마다 H의 자식 집합(H 안의 닫힌 진부분군을 모두 아래에 두는 닫힌 진부분군의 유한 집합)의 모든 원소가 목록의 류와 G-켤레이면 목록은 닫힌 류 전체이다(보조정리 DS (iii)).
#   켤레 판정: 닫힌 두 군이 G-켤레일 필요충분조건은 궤도 분할이 G의 원소로 옮겨지는 것이다(보조정리 LN (iii)). 분할 위의 작용 OnSetsDisjointSets로 RepresentativeAction을 쓴다.
# 방법(번호마다 자동으로 고른다):
#   L (|H| <= LATMAX): H의 부분군 켤레류 L을 모두 구해 닫힘 cl(L)(H 안에서 L의 궤도를 하나씩 제자리에 두는 원소 전체)을 목록과 견준다. H 아래의 닫힌 군은 모두 어떤 cl(L)이다.
#   Y (LATMAX < |H|이고 가장 큰 궤도 <= YMAXORB): H의 궤도 O와 O의 부분집합 Y(공집합과 O는 뺀다)마다 H_Y = Stab_H(Y)를 목록과 견준다(보조정리 DS (i); H-궤도 대표만).
#   S (그 밖): H와 같은 궤도 분할을 갖는 부분군의 H-켤레류를 극대부분군으로 내려가며 모으고, 극대부분군 M의 분할이 H의 것과 다르면 cl(M)을 목록과 견준다(보조정리 DS (ii)). 같은 분할의 류가 MAXS개를 넘으면 중단으로 적고 확인하지 않는다.
# 덮임: 방법 L로 확인한 H_i의 닫힌 부분군이 목록의 류 j와 켤레이면 H_j 아래의 닫힌 군도 모두 H_i 아래에 있어 이미 목록에 있다. COVFILE에 그런 j를 적어 두고 이후의 번호에서는 건너뛴다.
# 번호: 위수 내림차순(같으면 CLASSFILE의 순서)이고 1번은 G 자신이다. 작은 번호(위수가 큰 류)부터 확인해야 덮임이 쓸모 있다.
# 쓰는 법(저장소 맨 위 폴더에서): gap -q -o 3g -c "VB := 5; CLASSFILE := \"notes/linear_closed_classes_b5.g\"; COVFILE := \"covered_b5.g\"; IDXS := [1 .. 211];" scripts/verify_closed_list.g < /dev/null
#   번호마다 따로 돌릴 수 있고(IDXS := [i]) 번호는 서로 독립이다(덮임 파일만 공유한다). 출력의 "VERIFY 번호=..." 줄은 번호마다 하나이고 "새 류 0개"이면 통과이다. "NEW" 줄은 목록에 없는 닫힌 군이 나온 것이다.
#   GAP이 오류를 내면 "VERIFY 오류"를 적는다(그 번호는 확인되지 않은 것이다).
# 바꿀 값: VB(기본 5), CLASSFILE(필수), IDXS, LATMAX(기본 200), YMAXORB(기본 20), MAXS(방법 S에서 같은 분할의 류 수의 상한, 기본 400), FORCE("L", "Y", "S"; 방법을 고정한다),
#   NEWFILE(새 류를 적을 파일), COVFILE(덮임을 적는 파일), PROGRESS(방법 S, Y의 진행 출력 간격).
#   LISTCHECK := true; 를 주면 목록의 류가 모두 닫혔고 서로 켤레가 아닌지만 확인한다. TESTMAX := true; 를 주면 2-군의 극대부분군을 구하는 함수 MaxReps를 GAP 라이브러리의 함수와 견준다.
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(VB) then VB := 5; fi;
if not IsBound(LATMAX) then LATMAX := 200; fi;
if not IsBound(MAXS) then MAXS := 400; fi;
if not IsBound(YMAXORB) then YMAXORB := 20; fi;
vecs := NormedRowVectors(F^VB);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(VB, 2)), g -> Permutation(g, vecs, OnRight)));
allpts := [1 .. npts];
Read(CLASSFILE);
seeds0 := Concatenation([G], List(CLASSGENS, gl -> Group(Concatenation([()], List(gl, l -> PermList(l))))));
# 번호: 위수 내림차순(같으면 파일 순서)
ord := [1 .. Length(seeds0)];
SortBy(ord, i -> [-Size(seeds0[i]), i]);
seeds := List(ord, i -> seeds0[i]);

# 극대부분군의 켤레류 대표. 순열군의 MaximalSubgroupClassReps가 GAP 라이브러리 안에서 오류를 내는 경우가 있어(위수 32인 2-군 등; FamilyRange 오류),
# L이 2-군이면 프라티니 몫(기본 아벨 2-군)의 지표 2인 부분군의 원상으로 극대부분군을 구한다(2-군의 극대부분군은 모두 정규이므로 류가 곧 부분군이다).
MaxReps := function(L)
  local res, p, F, hom, Q, gens, d, v, k, hgens, i, M, ker, result, q, vs;
  if not (IsPGroup(L) and Size(L) > 1 and PrimePGroup(L) = 2) then return MaximalSubgroupClassReps(L); fi;
  F := FrattiniSubgroup(L);
  hom := NaturalHomomorphismByNormalSubgroup(L, F);
  Q := Image(hom);
  gens := IndependentGeneratorsOfAbelianGroup(Q);
  d := Length(gens);
  result := [];
  for vs in Tuples([0, 1], d) do
    if ForAll(vs, x -> x = 0) then continue; fi;
    k := Position(vs, 1);
    hgens := [];
    for i in [1 .. d] do
      if vs[i] = 0 then Add(hgens, gens[i]);
      elif i <> k then Add(hgens, gens[i] * gens[k]); fi;
    od;
    ker := Subgroup(Q, hgens);
    Add(result, PreImage(hom, ker));
  od;
  return result;
end;

PartOf := function(H) return Set(List(Orbits(H, allpts), Set)); end;
# 번호 idx의 확인 방법
MethodOf := function(idx)
  if IsBound(FORCE) then return FORCE; fi;
  if Size(seeds[idx]) <= LATMAX then return "L"; fi;
  if Maximum(List(sparts[idx], Length)) <= YMAXORB then return "Y"; fi;
  return "S";
end;
KeyOf := function(H)
  return [Size(H), SortedList(List(Orbits(H, allpts), o -> [Length(o), Size(Action(H, o))]))];
end;
skeys := List(seeds, KeyOf);
sparts := List(seeds, PartOf);

# 목록에서 C 와 G-켤레인 류의 번호(없으면 fail). 같은 분할은 한 번만 시험한다.
pcache := rec();
InSeeds := function(C)
  local k, p, i, str, res;
  p := PartOf(C);
  str := String(p);
  if IsBound(pcache.(str)) then return pcache.(str); fi;
  k := KeyOf(C);
  res := fail;
  for i in Positions(skeys, k) do
    if sparts[i] = p then res := i; break; fi;
    if RepresentativeAction(G, sparts[i], p, OnSetsDisjointSets) <> fail then res := i; break; fi;
  od;
  pcache.(str) := res;
  return res;
end;

# L <= H 의 닫힘(H 안에서 L 의 궤도를 하나씩 제자리에 두는 원소 전체)
ClosureIn := function(H, L)
  local st, o;
  st := H;
  for o in PartOf(L) do
    if Size(st) > Size(L) then st := Stabilizer(st, o, OnSets); fi;
  od;
  return st;
end;

# 방법 Y: H 의 궤도 O 와 O 의 부분집합 Y(공집합과 O 는 뺀다)마다 H_Y = Stab_H(Y)는 닫혔고 H 가 아니며, 닫힌 K < H 는 어떤 H_Y 에 든다(보조정리 DS (i)).
# Y 와 O \ Y 는 같은 H_Y 를 주므로 |Y| <= |O|/2 만 보고 H-궤도 대표만 쓴다. O 가 크면(2^|O|) 쓸 수 없다.
VerifyY := function(idx)
  local H, pH, t0, hit, nnew, nchild, O, k, subs, orbs, o, Y, S, C, j, nsub;
  H := seeds[idx];
  pH := sparts[idx];
  t0 := Runtime();
  hit := [];  nnew := 0;  nchild := 0;  nsub := 0;
  Print("시작: 번호 ", idx, " |H|=", Size(H), " 궤도 ", SortedList(List(pH, Length)), " (방법 Y)\n");
  for O in pH do
    if Length(O) < 2 then continue; fi;
    for k in [1 .. QuoInt(Length(O), 2)] do
      subs := Combinations(O, k);
      orbs := Orbits(H, subs, OnSets);
      nsub := nsub + Length(orbs);
      for o in orbs do
        Y := o[1];
        S := Stabilizer(H, Y, OnSets);
        C := ClosureIn(H, S);
        nchild := nchild + 1;
        j := InSeeds(C);
        if j = fail then
          nnew := nnew + 1;
          Print("NEW 번호 ", idx, " |C|=", Size(C), " 궤도 ", SortedList(List(Orbits(C, allpts), Length)), "\n");
          if IsBound(NEWFILE) then AppendTo(NEWFILE, "NEWCLASS := ", List(GeneratorsOfGroup(C), g -> ListPerm(g, npts)), ";\n"); fi;
        else
          AddSet(hit, j);
        fi;
      od;
    od;
    if IsBound(PROGRESS) then Print("진행 번호=", idx, " 궤도 크기 ", Length(O), " 처리, 자식 닫힘 ", nchild, "개, ", Int((Runtime() - t0) / 1000), "초\n"); fi;
  od;
  Print("VERIFY 번호=", idx, " |H|=", Size(H), " 방법=Y 확인 끝, 궤도 위 부분집합의 H-궤도 ", nsub, "개, 자식 닫힘 ", nchild, "개, 서로 다른 목록 번호 ", Length(hit), "개, 새 류 ", nnew, "개, ", Int((Runtime() - t0) / 1000), "초\n");
end;

# 방법 L로 확인한 번호 i의 부분군 격자에 든 닫힌 류 j는 H_j 아래의 닫힌 군이 모두 H_i 아래에 있어 이미 확인된 것이다(덮임). COVFILE에 덮인 번호를 적어 둔다.
COVERED := [];
VerifyOne := function(idx)
  local H, pH, t0, hit, nnew, sreps, skeys2, work, L, M, k, found, i, mode, nmax, nl, seenp, cls, c, p, C, j, trunc, nchild, newl;
  if IsBound(COVFILE) and IsExistingFile(COVFILE) then Read(COVFILE); fi;
  if idx in COVERED then
    Print("VERIFY 번호=", idx, " |H|=", Size(seeds[idx]), " 덮임(방법 L로 확인한 더 큰 류의 부분군 격자 안에 있다), 건너뜀\n");
    return;
  fi;
  mode := MethodOf(idx);
  if mode = "Y" then VerifyY(idx); return; fi;
  H := seeds[idx];
  pH := sparts[idx];
  t0 := Runtime();
  hit := [];  nnew := 0;  trunc := false;  nmax := 0;  nchild := 0;
  Print("시작: 번호 ", idx, " |H|=", Size(H), " 궤도 ", SortedList(List(pH, Length)), " (방법 ", mode, ")\n");
  if mode = "L" then
    cls := ConjugacyClassesSubgroups(H);
    nl := Length(cls);
    seenp := [];
    for c in cls do
      L := Representative(c);
      p := PartOf(L);
      if p = pH or p in seenp then continue; fi;
      AddSet(seenp, p);
      C := ClosureIn(H, L);
      nchild := nchild + 1;
      j := InSeeds(C);
      if j = fail then
        nnew := nnew + 1;
        Print("NEW 번호 ", idx, " |C|=", Size(C), " 궤도 ", SortedList(List(Orbits(C, allpts), Length)), "\n");
        if IsBound(NEWFILE) then AppendTo(NEWFILE, "NEWCLASS := ", List(GeneratorsOfGroup(C), g -> ListPerm(g, npts)), ";\n"); fi;
      else
        AddSet(hit, j);
      fi;
    od;
  else
    sreps := [H];  skeys2 := [KeyOf(H)];  work := [H];
    while Length(work) > 0 do
      if Length(sreps) > MAXS then trunc := true; break; fi;
      L := Remove(work, 1);
      if Size(L) = 1 then continue; fi;
      for M in MaxReps(L) do
        nmax := nmax + 1;
        if PartOf(M) = pH then
          k := KeyOf(M);
          found := false;
          for i in Positions(skeys2, k) do
            if IsConjugate(H, sreps[i], M) then found := true; break; fi;
          od;
          if not found then
            Add(sreps, M); Add(skeys2, k); Add(work, M);
            if IsBound(PROGRESS) and Length(sreps) mod PROGRESS = 0 then
              Print("진행 번호=", idx, " 같은 분할의 류 ", Length(sreps), "개, 대기 ", Length(work), "개, 자식 닫힘 ", nchild, "개, ", Int((Runtime() - t0) / 1000), "초\n");
            fi;
          fi;
        else
          C := ClosureIn(H, M);
          nchild := nchild + 1;
          j := InSeeds(C);
          if j = fail then
            nnew := nnew + 1;
            Print("NEW 번호 ", idx, " |C|=", Size(C), " 궤도 ", SortedList(List(Orbits(C, allpts), Length)), "\n");
            if IsBound(NEWFILE) then AppendTo(NEWFILE, "NEWCLASS := ", List(GeneratorsOfGroup(C), g -> ListPerm(g, npts)), ";\n"); fi;
          else
            AddSet(hit, j);
          fi;
        fi;
      od;
    od;
    nl := Length(sreps);
  fi;
  if mode = "L" then
    Print("HITS 번호=", idx, " : ", hit, "\n");
    if IsBound(COVFILE) and nnew = 0 then
      for j in hit do AppendTo(COVFILE, "AddSet(COVERED, ", j, ");\n"); od;
    fi;
  fi;
  if trunc then
    Print("VERIFY 번호=", idx, " |H|=", Size(H), " 방법=", mode, " 중단(같은 분할의 부분군 류가 ", MAXS, "개 초과), 새 류 ", nnew, "개, ", Int((Runtime() - t0) / 1000), "초\n");
  else
    Print("VERIFY 번호=", idx, " |H|=", Size(H), " 방법=", mode, " 확인 끝, 부분군 류(방법 L) 또는 같은 분할의 류(방법 S) ", nl, "개, 자식 닫힘 ", nchild, "개, 서로 다른 목록 번호 ", Length(hit), "개, 새 류 ", nnew, "개, ", Int((Runtime() - t0) / 1000), "초\n");
  fi;
end;

# 목록의 점검: 각 류가 닫혔는지(G 안에서 궤도를 하나씩 제자리에 두는 원소 전체의 위수가 |H|인지), 서로 켤레가 아닌지(같은 열쇠인 쌍의 분할이 G-동치가 아닌지)
ListCheck := function()
  local i, j, st, o, nbad, nn;
  nbad := 0;
  for i in [1 .. Length(seeds)] do
    st := G;
    for o in sparts[i] do
      if Size(st) > Size(seeds[i]) and Length(o) < npts then st := Stabilizer(st, o, OnSets); fi;
    od;
    if Size(st) <> Size(seeds[i]) then nbad := nbad + 1; Print("LISTCHECK 닫히지 않음 번호=", i, " |H|=", Size(seeds[i]), " 닫힘의 위수 ", Size(st), "\n"); fi;
  od;
  nn := 0;
  for i in [1 .. Length(seeds)] do
    for j in [i + 1 .. Length(seeds)] do
      if skeys[i] = skeys[j] then
        nn := nn + 1;
        if sparts[i] = sparts[j] or RepresentativeAction(G, sparts[i], sparts[j], OnSetsDisjointSets) <> fail then
          nbad := nbad + 1; Print("LISTCHECK 켤레 번호=", i, " ", j, "\n");
        fi;
      fi;
    od;
  od;
  Print("LISTCHECK 끝: 류 ", Length(seeds), "개(G 포함), 같은 열쇠의 쌍 ", nn, "개, 문제 ", nbad, "개\n");
end;

# 2-군의 극대부분군을 구하는 MaxReps를 GAP 라이브러리의 MaximalSubgroupClassReps와 견준다(라이브러리가 되는 경우만)
TestMaxReps := function()
  local P, L, r1, a, b, sa, sb, nt, nbad, nerr, t;
  P := SylowSubgroup(G, 2);
  Reset(GlobalMersenneTwister, 5);
  nt := 0;  nbad := 0;  nerr := 0;
  for t in [1 .. 60] do
    L := Subgroup(P, List([1 .. Random([1 .. 4])], i -> Random(P)));
    if Size(L) < 2 then continue; fi;
    r1 := CALL_WITH_CATCH(MaximalSubgroupClassReps, [L]);
    if r1[1] <> true then nerr := nerr + 1; continue; fi;
    a := r1[2];
    b := MaxReps(L);
    sa := Set(List(a, M -> AsSet(Elements(M))));
    sb := Set(List(b, M -> AsSet(Elements(M))));
    nt := nt + 1;
    if sa <> sb then nbad := nbad + 1; Print("TESTMAX 불일치 |L|=", Size(L), "\n"); fi;
  od;
  Print("TESTMAX 끝: |P|=", Size(P), ", 시험 ", nt, "개, 불일치 ", nbad, "개, 라이브러리 오류 ", nerr, "개\n");
end;

if IsBound(LISTCHECK) and LISTCHECK then ListCheck(); QUIT_GAP(0); fi;
if IsBound(TESTMAX) and TESTMAX then TestMaxReps(); QUIT_GAP(0); fi;
if IsBound(IDXS) then
  Print("목록 크기 ", Length(seeds), "\n");
  for i in IDXS do
    res := CALL_WITH_CATCH(VerifyOne, [i]);
    if res[1] <> true then Print("VERIFY 오류 번호=", i, " (GAP 오류로 확인하지 못함)\n"); fi;
  od;
  QUIT_GAP(0);
fi;
