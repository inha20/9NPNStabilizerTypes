# scripts/check_linear_closed.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 선형 문제의 점검: GL(b,2)의 닫힌 부분군 H마다 (D_lin(H), c_lin(H))를 센다.
# 정의(노트 3절 (22)의 명제 INF): GL(b,2)가 W = F_2^b의 0 아닌 점 2^b - 1개에 작용한다. H가 닫혔다는 것은 H의 궤도를 하나씩 제자리에 두는 GL(b,2)의 원소가 H뿐이라는 것이다.
#   D_lin(H) = N_{GL(b,2)}(H)/H가 H-궤도 위에서 갖는 구별수(그 몫은 궤도 위에 충실하게 작용한다),
#   c_lin(H) = 점의 색칠 가운데 GL(b,2) 안 안정자군이 정확히 H인 것의 최소 색 수(H = GL(b,2)이면 1).
# 명제 INF에 따라 팽창 K_{Z,H}의 (D, c)는 (D_lin, max(2, c_lin))이다. 나타나는 것은 c_lin <= 2인 것과 같다.
# 이 스크립트는 GL(b,2)의 부분군 켤레류를 모두 만들어(ConjugacyClassesSubgroups) 닫힌 류마다 한 줄을 적는다.
# 값 [하한, 상한]은 check_inflation_family.g의 DistInfo, ClinInfo와 같은 방법으로 센다(전수로 훑은 경우에만 하한이 오른다).
# c_lin >= D_lin(H = Stab(chi)이면 chi는 N/H의 H-궤도 위 작용의 구별 색칠이므로)을 c_lin의 하한에 반영한다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 7g -c "LINB := 4;" scripts/check_linear_closed.g < /dev/null
#   b = 5는 닫힌 류의 목록을 파일에서 읽는다: gap -q -o 7g -c "LINB := 5; CLASSFILE := \"notes/linear_closed_classes_b5.g\"; EXD := 140000;" scripts/check_linear_closed.g < /dev/null
#   (파일은 CLASSGENS := [[생성원의 점 순열 목록], ...];를 담는다. 이 목록은 scripts/sample_closed_gl5.g로 모으고 scripts/verify_closed_list.g로 완전함을 확인한 것이다. 닫히지 않은 군이 섞여도 닫힘을 먼저 시험해 거른다.)
#   b = 5에서 EXD = 140000이면 2색칠 2^17개를 모두 훑어 구별수의 하한이 정확해진다(기본 70000에서는 17개 궤도의 한 류가 미정으로 남는다).
# 바꿀 값: LINB(기본 4), CLASSFILE(없으면 b = 3, 4에서 직접 만든다), SAMPLEC, EXMAX, EXD, EXR(위 스크립트와 같은 뜻), FROMIDX, TOIDX(처리할 류 번호 범위; 기본 전부), ONLY(처리할 류 번호 목록)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(LINB) then LINB := 4; fi;
if not IsBound(SAMPLEC) then SAMPLEC := 300; fi;
if not IsBound(EXMAX) then EXMAX := 40000; fi;
if not IsBound(EXD) then EXD := 70000; fi;
if not IsBound(EXR) then EXR := 3000; fi;
Reset(GlobalMersenneTwister, 20261227);

HasDistCol := function(Q, k, c)
  local tot, tr, f, stab, j, S, exh;
  exh := (c^k <= EXD);
  if exh then tot := c^k; else tot := EXR; fi;
  for tr in [0 .. tot - 1] do
    if exh then f := List([1 .. k], i -> (QuoInt(tr, c^(i - 1)) mod c) + 1);
    else f := List([1 .. k], i -> Random([1 .. c])); fi;
    stab := Q;
    for j in [1 .. c - 1] do
      S := Filtered([1 .. k], i -> f[i] = j);
      if Length(S) > 0 then stab := Stabilizer(stab, S, OnSets); fi;
      if Size(stab) = 1 then return [true, exh]; fi;
    od;
    if Size(stab) = 1 then return [true, exh]; fi;
  od;
  return [false, exh];
end;

DistInfo := function(Q0, k0)
  local c, r, lo, exact, mv, Q, k;
  if Size(Q0) = 1 then return [1, 1]; fi;
  mv := MovedPoints(Q0);
  Q := Action(Q0, mv);
  k := Length(mv);
  lo := 2; exact := true;
  for c in [2 .. k] do
    r := HasDistCol(Q, k, c);
    if r[1] then
      if exact then return [c, c]; else return [lo, c]; fi;
    fi;
    if not r[2] then exact := false; else if exact then lo := c + 1; fi; fi;
  od;
  return [lo, k];
end;

ColAssign := function(tr, q, k, exh)
  if exh then return List([1 .. k], i -> (QuoInt(tr, q^(i - 1)) mod q) + 1); fi;
  return List([1 .. k], i -> Random([1 .. q]));
end;

ClinInfo := function(imP, Hp, npts)
  local orbs, k, q, ex, tot, tr, assign, cls, stab, j, lo, exact;
  if Size(Hp) = Size(imP) then return [1, 1]; fi;
  orbs := Orbits(Hp, [1 .. npts]);
  k := Length(orbs);
  lo := 2; exact := true;
  for q in [2 .. k] do
    ex := (q^k <= EXMAX);
    if ex then tot := q^k; else tot := SAMPLEC * q; fi;
    for tr in [0 .. tot - 1] do
      assign := ColAssign(tr, q, k, ex);
      cls := List([1 .. q - 1], jj -> Set(Concatenation(List(Filtered([1 .. k], i -> assign[i] = jj), i -> orbs[i]))));
      stab := imP;
      for j in [1 .. q - 1] do
        if Size(stab) > Size(Hp) and Length(cls[j]) > 0 then stab := Stabilizer(stab, cls[j], OnSets); fi;
      od;
      if Size(stab) = Size(Hp) then
        if exact then return [q, q]; else return [lo, q]; fi;
      fi;
    od;
    if not ex then exact := false; else if exact then lo := q + 1; fi; fi;
  od;
  return [lo, k];
end;

RangeStr := function(r)
  if r[1] = r[2] then return String(r[1]); fi;
  return Concatenation(String(r[1]), "..", String(r[2]));
end;

RunLin := function(b)
  local npts, vecs, G, reps, ncl, idx, Hp, orbsH, kH, stabP, o, Nlin, actL, Dlin, Clin, nclosed, nopen, dist, key, pres, line,
        t0, t1, nd, cnt, gens, fromi, toi, keys, k, diff2;
  npts := 2^b - 1;
  vecs := NormedRowVectors(F^b);
  G := Group(List(GeneratorsOfGroup(GL(b, 2)), g -> Permutation(g, vecs, OnRight)));
  if IsBound(CLASSFILE) then
    Read(CLASSFILE);
    reps := List(CLASSGENS, gl -> Group(Concatenation([()], List(gl, l -> PermList(l)))));
  else
    reps := List(ConjugacyClassesSubgroups(G), Representative);
  fi;
  ncl := Length(reps);
  fromi := 1; toi := ncl;
  if IsBound(FROMIDX) then fromi := FROMIDX; fi;
  if IsBound(TOIDX) then toi := Minimum(TOIDX, ncl); fi;
  nclosed := 0; nopen := 0; dist := []; diff2 := 0;
  t0 := Runtime();
  for idx in [fromi .. toi] do
    if IsBound(ONLY) and not idx in ONLY then continue; fi;
    Hp := reps[idx];
    orbsH := Set(List(Orbits(Hp, [1 .. npts]), Set));
    kH := Length(orbsH);
    stabP := G;
    for o in orbsH do
      if Size(stabP) > Size(Hp) then stabP := Stabilizer(stabP, o, OnSets); fi;
    od;
    if Size(stabP) <> Size(Hp) then nopen := nopen + 1; continue; fi;
    nclosed := nclosed + 1;
    Nlin := Normalizer(G, Hp);
    actL := Action(Nlin, orbsH, OnSets);
    Dlin := DistInfo(actL, kH);
    Clin := ClinInfo(G, Hp, npts);
    # c_lin >= D_lin(몫의 구별 색칠이 필요하므로): 하한에 반영한다
    if Clin[1] < Dlin[1] then Clin[1] := Dlin[1]; fi;
    if Clin[1] > Clin[2] then Clin[2] := Clin[1]; fi;
    if Clin[2] <= 2 then pres := "나타남"; elif Clin[1] >= 3 then pres := "안나타남"; else pres := "미정"; fi;
    key := Concatenation("D=", RangeStr(Dlin), " c_lin=", RangeStr(Clin), " ", pres);
    Add(dist, key);
    Print("LIN b=", b, " 류=", idx, "/", ncl, " |H|=", Size(Hp), " H궤도수=", kH, " 궤도크기=", SortedList(List(orbsH, Length)), " |N/H|=", Size(actL),
          " D_lin=", RangeStr(Dlin), " c_lin=", RangeStr(Clin), " 판정=", pres, "\n");
    if Clin[1] >= Dlin[2] + 2 then diff2 := diff2 + 1; Print("LIN 차이>=2 b=", b, " 류=", idx, " D_lin<=", Dlin[2], " c_lin>=", Clin[1], "\n"); fi;
  od;
  for key in Collected(SortedList(dist)) do Print("LIN 분포 b=", b, " ", key[1], " : ", key[2], "개\n"); od;
  Print("LIN 요약 b=", b, ": 류 ", ncl, "개 중 처리 ", fromi, "..", toi, ", 닫히지 않음 ", nopen, "개, 닫힘 ", nclosed, "개, c_lin >= D_lin + 2가 확실한 류 ", diff2, "개, ", Runtime() - t0, " ms\n");
end;

RunLin(LINB);
QUIT_GAP(0);
