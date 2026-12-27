# scripts/check_inflation_family.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (22)의 명제 INF(팽창 K_{Z,H})의 점검. 설정은 (14)와 같다: V = F_2^m, A = GL(m,2), Gamma = V x| A.
# a >= 2, b >= 2, m = a + b, Z <= V, dim Z = a, P_Z = Z의 A 안 안정자군, H <= GL(V/Z) = GL(b,2)일 때
#   K_{Z,H} = {g in P_Z : g가 V/Z에 일으키는 사상이 H에 든다}   (H = 1이면 K_{a,b}).
# 명제 INF의 주장: H가 닫혔으면(H의 궤도를 하나씩 제자리에 두는 GL(b,2)의 원소가 H뿐이면) K_{Z,H}는 Gamma 안에서 닫혔고 고정 벡터가 없으며,
#   D(K) = D_lin(H)(N_{GL(b,2)}(H)/H가 H-궤도 위에서 갖는 구별수), c(K) = max(2, c_lin(H)),
#   c_lin(H) = (V/Z)의 0 아닌 점 2^b - 1개의 색칠 가운데 GL(b,2) 안 안정자군이 정확히 H인 것의 최소 색 수이고, K가 나타나는 것은 c_lin(H) <= 2인 것과 같다.
# 이 스크립트는 GL(b,2)의 부분군 켤레류 H마다 K = K_{Z,H}를 정의대로 만들어 다음을 센다(명제의 식을 쓰지 않고 센다).
#   닫힘(Gamma 안에서 모든 K-궤도를 제자리에 두는 원소가 K뿐인가), 고정 벡터 없음, K-궤도 크기,
#   D = 정규화군 몫(K-궤도 분할을 보존하는 GL의 원소 전체를 K로 나눈 군)의 K-궤도 위 구별수([하한..상한]),
#   나타남(= W와 나머지의 Gamma 안 안정화군이 K인 K-불변 W가 있는가; 무작위 W 탐색과, K-궤도 수가 KMAXEX 이하이면 전수),
#   c(안 나타나는 유형이면 안정화군이 K인 q색 색칠의 최소 색 수),
#   D_lin(H), c_lin(H)(GL(b,2)의 점 작용만으로 센다).
# c의 탐색은 K의 불변 색칠이 몫 색칠(H-궤도 위의 색칠; GL(b,2) 안 안정자군이 H)에서 온다는 사실을 쓴다: 몫 색칠을 만들고
# 0의 색 alpha와 Z - 0의 색 beta를 고르는 모든 방법을 Gamma 안 안정화군으로 시험한다(색칠 하나당 Gamma의 안정자군 사슬 계산).
# 줄 "INF ..."는 닫힌 류마다 하나이고 요약 줄은 (a, b)마다 센 개수를 적는다(D = D_lin인 류의 수, c = max(2, c_lin)인 류의 수 포함).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 7g -c "INFLIST := [[2,3],[3,3],[4,3]];" scripts/check_inflation_family.g < /dev/null
# 바꿀 값은 -c로 먼저 정한다: INFLIST(쌍 (a, b)의 목록; 기본 [[2,3],[3,3],[2,4]]), SAMPLEC(무작위 시도수; 기본 300), KMAXEX(전수로 세는 K-궤도 수의 상한; 기본 12),
# EXMAX(색칠을 전수로 훑는 수의 상한 q^k; 기본 40000), EXD, EXR(구별수 탐색의 전수 상한과 무작위 개수), CAND(한 q에서 시험할 몫 색칠의 상한; 기본 150)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(INFLIST) then INFLIST := [[2, 3], [3, 3], [2, 4]]; fi;
if not IsBound(SAMPLEC) then SAMPLEC := 300; fi;
if not IsBound(KMAXEX) then KMAXEX := 12; fi;
if not IsBound(EXMAX) then EXMAX := 40000; fi;
if not IsBound(EXD) then EXD := 70000; fi;
if not IsBound(EXR) then EXR := 3000; fi;
if not IsBound(CAND) then CAND := 150; fi;
Reset(GlobalMersenneTwister, 20261227);

# 구별수 D(Q): Q는 [1..k]에 작용하는 치환군. c색 색칠 가운데 안정자군이 자명한 것이 있는지를 c^k <= EXD이면 전수로, 아니면 무작위 EXR개로 본다.
# 값은 [하한, 상한] 쌍이다(하한은 그보다 작은 색의 색칠을 전수로 모두 훑어 없음을 본 경우에만 오른다). check_subspace_families.g의 같은 이름의 함수와 같다.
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

# c_lin(H): 점 [1..npts] 위의 군 imP 안에서 안정자군이 정확히 Hp인 색칠(Hp-궤도 위의 색칠)의 최소 색 수 [하한, 상한]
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

RunAB := function(a, b)
  local m, allv, nv, pos0, gensL, Pall, gensT, Gam, e, vp, Om, Zs, Zstar, PZ, cosets, cosetIdx, i, v, hom, im, zc, pts, ahom, imP, npts,
        classes, cl, ncl, idx, Him, Hp, K, ksz, orbX, orbOm, korb, Sg, o, Npart, act, Dinfo, orbsH, kH, Clin, pres, fcount, exh, basis, tr, mask, W, W2,
        verdict, cstr, found, lowb, q, assign, korbOf, S3, j, alpha, beta, cands, stabP, clsP, colcls,
        cnt, Dlin, Nlin, actL, fstr, D, nSkipLin, nSkipGam, extra, cnum, cexact, ex, tot;
  m := a + b;
  allv := Elements(F^m);  nv := Length(allv);  pos0 := Position(allv, Zero(F^m));
  gensL := List(GeneratorsOfGroup(GL(m, 2)), g -> Permutation(g, allv, OnRight));
  Pall := Group(gensL);
  gensT := List([1 .. m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
  Gam := Group(Concatenation(gensL, gensT));
  e := IdentityMat(m, F);
  vp := function(rs)
    if Length(rs) = 0 then return [pos0]; fi;
    return Set(List(Elements(Subspace(F^m, rs)), v -> Position(allv, v)));
  end;
  Om := Difference([1 .. nv], [pos0]);
  Zs := vp(e{[1 .. a]});
  Zstar := Difference(Zs, [pos0]);
  PZ := Stabilizer(Pall, Zs, OnSets);
  cosets := Set(List([1 .. nv], i -> Set(List(Zs, z -> Position(allv, allv[i] + allv[z])))));
  cosetIdx := [];
  for i in [1 .. Length(cosets)] do for v in cosets[i] do cosetIdx[v] := i; od; od;
  hom := ActionHomomorphism(PZ, cosets, OnSets);
  im := Image(hom);
  if Size(im) <> Size(GL(b, 2)) then Print("INF 상의 위수 불일치 a=", a, " b=", b, "\n"); fi;
  zc := Position(cosets, Zs);
  pts := Difference([1 .. Length(cosets)], [zc]);
  ahom := ActionHomomorphism(im, pts);
  imP := Image(ahom);
  npts := Length(pts);
  classes := ConjugacyClassesSubgroups(im);
  ncl := Length(classes);
  cnt := rec(total := 0, present := 0, absf0 := 0, absfpos := 0, unresolved := 0, deq := 0, dne := 0, dunk := 0, ceq := 0, cne := 0, cunk := 0);
  nSkipLin := 0; nSkipGam := 0;
  for idx in [1 .. ncl] do
    Him := Representative(classes[idx]);
    Hp := Image(ahom, Him);
    orbsH := Set(List(Orbits(Hp, [1 .. npts]), Set));
    kH := Length(orbsH);
    # 선형 닫힘: H가 자기 궤도를 하나씩 제자리에 두는 원소 전체와 같은가
    stabP := imP;
    for o in orbsH do stabP := Stabilizer(stabP, o, OnSets); od;
    if Size(stabP) <> Size(Hp) then nSkipLin := nSkipLin + 1; continue; fi;
    K := PreImage(hom, Him);
    ksz := Size(K);
    if ksz <> Size(Him) * Size(GL(a, 2)) * 2^(a * b) then Print("INF 위수 불일치 a=", a, " b=", b, " 류=", idx, "\n"); fi;
    orbX := Set(List(Orbits(K, [1 .. nv]), Set));
    orbOm := Filtered(orbX, o -> o <> [pos0]);
    korb := Length(orbOm);
    Sg := Gam;
    for o in orbX do Sg := Stabilizer(Sg, o, OnSets); od;
    if Size(Sg) <> ksz then nSkipGam := nSkipGam + 1; Print("INF 선형 닫힘인데 Gamma에서 닫히지 않음 a=", a, " b=", b, " 류=", idx, "\n"); continue; fi;
    if Number(orbOm, o -> Length(o) = 1) > 0 then Print("INF 고정 벡터 있음 a=", a, " b=", b, " 류=", idx, "\n"); continue; fi;
    cnt.total := cnt.total + 1;
    # K-궤도는 Z - 0과 H-궤도의 원상이다(손으로 보인 것을 확인한다)
    korbOf := List(orbsH, O -> Set(Concatenation(List(O, p -> cosets[pts[p]]))));
    if [Zstar] <> Set(Filtered(orbOm, o -> IsSubset(Zs, o))) or Set(korbOf) <> Set(Filtered(orbOm, o -> not IsSubset(Zs, o))) then
      Print("INF 궤도 구조 불일치 a=", a, " b=", b, " 류=", idx, "\n");
    fi;
    # D
    Npart := Stabilizer(Pall, orbX, OnSetsDisjointSets);
    act := Action(Npart, orbX, OnSets);
    Dinfo := DistInfo(act, Length(orbX));
    # D_lin(H): N_{GL(b,2)}(H)/H가 H-궤도 위에서 갖는 구별수(선형 쪽에서 따로 센 값; D와 같아야 한다)
    Nlin := Normalizer(imP, Hp);
    actL := Action(Nlin, orbsH, OnSets);
    Dlin := DistInfo(actL, kH);
    Clin := ClinInfo(imP, Hp, npts);
    # 나타남과 f
    pres := false; fcount := 0; exh := false; basis := "";
    if Dinfo[1] >= 3 then
      exh := true; basis := "D>=3";
    else
      for tr in [1 .. SAMPLEC] do
        if pres or korb < 2 then break; fi;
        mask := Random([1 .. 2^korb - 2]);
        W := [];
        for i in [1 .. korb] do if (QuoInt(mask, 2^(i - 1)) mod 2) = 1 then Append(W, orbOm[i]); fi; od;
        W := Set(W);
        if Size(Stabilizer(Pall, W, OnSets)) = ksz then
          if Size(Stabilizer(Gam, W, OnSets)) = ksz then pres := true; fi;
        fi;
      od;
      if not pres and korb <= KMAXEX then
        exh := true; basis := "전수";
        for mask in [0 .. 2^(korb - 1) - 1] do
          W := [];
          for i in [1 .. korb - 1] do if (QuoInt(mask, 2^(i - 1)) mod 2) = 1 then Append(W, orbOm[i]); fi; od;
          W := Set(W);
          if Length(W) > 0 and Size(Stabilizer(Pall, W, OnSets)) = ksz then
            fcount := fcount + 2;
            W2 := Difference(Om, W);
            if Size(Stabilizer(Gam, W, OnSets)) = ksz or Size(Stabilizer(Gam, W2, OnSets)) = ksz then pres := true; fi;
          fi;
        od;
      fi;
    fi;
    if exh and not pres then fstr := String(fcount); else fstr := "-"; fi;
    if Dinfo[1] = Dinfo[2] then D := String(Dinfo[1]); else D := Concatenation(String(Dinfo[1]), "..", String(Dinfo[2])); fi;
    cnum := 0; cexact := false;
    if pres then
      verdict := "나타남(c=2)"; cnt.present := cnt.present + 1; cstr := "2"; cnum := 2; cexact := true;
    else
      if exh and fcount = 0 then verdict := "안나타남f=0"; cnt.absf0 := cnt.absf0 + 1;
      elif exh then verdict := "안나타남f>0"; cnt.absfpos := cnt.absfpos + 1;
      else verdict := "미정(나타남 못 찾음)"; cnt.unresolved := cnt.unresolved + 1; fi;
      # c: 몫 색칠(H-궤도 위의 q색 색칠; 선형 안정자군이 정확히 H인 것)과 0의 색 alpha, Z - 0의 색 beta를 모두 시험한다
      if exh then lowb := Maximum(3, Dinfo[1], Clin[1]); else lowb := Maximum(2, Dinfo[1], Clin[1]); fi;
      found := false; cstr := "?"; extra := true;
      for q in [lowb .. lowb + 2] do
        if found then break; fi;
        ex := (q^kH <= EXMAX);
        if ex then tot := q^kH; else tot := 30 * SAMPLEC; fi;
        cands := [];
        for tr in [0 .. tot - 1] do
          if Length(cands) >= CAND then break; fi;
          assign := ColAssign(tr, q, kH, ex);
          clsP := List([1 .. q - 1], jj -> Set(Concatenation(List(Filtered([1 .. kH], i -> assign[i] = jj), i -> orbsH[i]))));
          stabP := imP;
          for j in [1 .. q - 1] do
            if Size(stabP) > Size(Hp) and Length(clsP[j]) > 0 then stabP := Stabilizer(stabP, clsP[j], OnSets); fi;
          od;
          if Size(stabP) = Size(Hp) then Add(cands, assign); fi;
        od;
        for assign in cands do
          if found then break; fi;
          for alpha in [1 .. q] do
            if found then break; fi;
            for beta in [1 .. q] do
              colcls := List([1 .. q - 1], jj -> Set(Concatenation(Concatenation(List(Filtered([1 .. kH], i -> assign[i] = jj), i -> korbOf[i])),
                                                                  Filtered([pos0], x -> alpha = jj), Filtered(Zstar, x -> beta = jj))));
              S3 := Gam;
              for j in [1 .. q - 1] do
                if Size(S3) > ksz and Length(colcls[j]) > 0 then S3 := Stabilizer(S3, colcls[j], OnSets); fi;
              od;
              if Size(S3) = ksz then found := true; break; fi;
            od;
          od;
        od;
        if found then
          cnum := q; cexact := (q = lowb and exh);
          if q = lowb and exh then cstr := Concatenation(String(q), "(정확)");
          else cstr := Concatenation("<=", String(q)); fi;
        else
          if not ex then extra := false; fi;
        fi;
      od;
      if not found then
        if extra and Length(cands) < CAND then cstr := Concatenation(">", String(lowb + 2));
        else cstr := Concatenation("?(", String(lowb), "~", String(lowb + 2), "색에서 못 찾음)"); fi;
      fi;
    fi;
    if Clin[1] = Clin[2] then cl := String(Clin[1]); else cl := Concatenation(String(Clin[1]), "..", String(Clin[2])); fi;
    # 명제 INF와의 비교: c = max(2, c_lin)이고 D = D_lin인가(정확한 값끼리만 비교한다)
    if cnum > 0 and cexact and Clin[1] = Clin[2] then
      if cnum = Maximum(2, Clin[1]) then cnt.ceq := cnt.ceq + 1; else cnt.cne := cnt.cne + 1; fi;
    else cnt.cunk := cnt.cunk + 1; fi;
    if Dinfo[1] = Dinfo[2] and Dlin[1] = Dlin[2] then
      if Dinfo[1] = Dlin[1] then cnt.deq := cnt.deq + 1; else cnt.dne := cnt.dne + 1; fi;
    else cnt.dunk := cnt.dunk + 1; fi;
    Print("INF m=", m, " a=", a, " b=", b, " 류=", idx, "/", ncl, " |H|=", Size(Him), " H궤도수=", kH, " |K|=", ksz, " K궤도크기=", SortedList(List(orbOm, Length)),
          " 닫힘=true 고정벡터=0 f=", fstr, " 근거=", basis, " |N/K|=", Size(act), " D=", D, " D_lin=", Dlin[1], "..", Dlin[2],
          " c_lin=", cl, " c=", cstr, " 판정=", verdict, "\n");
  od;
  Print("INF 요약 m=", m, " a=", a, " b=", b, ": GL(", b, ",2)의 부분군 류 ", ncl, "개, 선형으로 닫히지 않음 ", nSkipLin, "개, 시험한 닫힌 류 ", cnt.total,
        "개, 나타남 ", cnt.present, ", 안나타남f=0 ", cnt.absf0, ", 안나타남f>0 ", cnt.absfpos, ", 미정 ", cnt.unresolved,
        "; D = D_lin인 류 ", cnt.deq, "개, 다른 류 ", cnt.dne, "개, 비교 못 한 류 ", cnt.dunk,
        "개; c = max(2, c_lin)인 류 ", cnt.ceq, "개, 다른 류 ", cnt.cne, "개, 비교 못 한 류 ", cnt.cunk, "개\n");
end;

for ab in INFLIST do RunAB(ab[1], ab[2]); od;
QUIT_GAP(0);
