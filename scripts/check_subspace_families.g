# scripts/check_subspace_families.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (22): 부분공간의 안정자군으로 만든 두 가족의 점검(A = GL(m,2)).
#  (TRI) 세 부분공간의 안정자군의 교집합 K = P_{S1} ∩ P_{S2} ∩ P_{S3}.
#        세 부분공간의 짝(S1, S2, S3)은 GL(m,2)에 대해 유한 개의 류뿐이다(별 모양 사분 도식 D4의 표현; 단사 사상인 경우 분해 불가능한 것은 아홉 가지):
#        차원 1짜리 조각 여덟 가지(그 직선이 S1, S2, S3 가운데 어느 것에 드는가: 공집합, {1}, {2}, {3}, {1,2}, {1,3}, {2,3}, {1,2,3})와
#        차원 2짜리 조각 하나(평면과 그 안의 서로 다른 세 직선이 각각 S1, S2, S3에 드는 것; F_2에서는 사영직선의 세 점이라 S3 대칭이 있다).
#        그래서 류는 조각의 개수 벡터 (n_1, ..., n_8, n_9), n_1 + ... + n_8 + 2 n_9 = m으로 센다(S1, S2, S3 이름을 바꾸는 6가지를 같게 본다).
#  (KAB) V = Z (+) U, dim Z = a, dim U = b, m = a + b에서 K_{a,b} = {g in GL(m,2) : g Z = Z이고 g가 V/Z에 자명하게 작용한다} = GL(a,2) ⋉ Hom(F_2^b, F_2^a).
# 류마다 K를 만들고 다음을 정의대로 센다: 고정 벡터(0이 아닌 벡터 가운데 K가 모두 고정하는 것), 닫힘(모든 K-궤도를 집합으로 제자리에 두는 AGL(m,2)의 원소가 K뿐인가).
# 고정 벡터가 없고 닫힌 K에서만 다음을 적는다:
#   |N/K|(K-궤도 분할을 보존하는 GL의 원소 전체를 K로 나눈 값)와 구별수 D(작은 군은 전수, 큰 색칠 수는 무작위로 구한 [하한..상한]),
#   f = #{K-궤도의 합집합 W (Omega의 부분집합) : Stab_GL(W) = K}(D >= 3이면 f = 0이라 세지 않는다), 나타남 = (W, 나머지)의 AGL(m,2) 안 안정화군이 K인 W가 있는가(c = 2),
#   안 나타나는 유형이면 안정화군이 K인 q색 색칠(0은 마지막 부류)을 q = max(3, D)부터 찾아 c를 적는다("정확" = 하계(c >= 3, c >= D)와 같은 q에서 찾음).
# 줄 "TRI ..."와 "KAB ..."는 고정 벡터가 없고 닫힌 류마다 하나이고, 요약 줄은 m마다 모든 류의 개수를 적는다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 8g scripts/check_subspace_families.g < /dev/null
# 바꿀 값은 -c로 먼저 정한다: MLIST(m 목록; 기본 [4, 5, 6]), FAMILIES(기본 ["TRI", "KAB"]), KABLIST(기본 [[2,2],[2,3],[3,2],[3,3],[2,4],[4,2]]; a + b가 m인 것만 돈다),
# SAMPLEC(무작위 시도수; 기본 300), KMAXEX(전수로 세는 궤도 수의 상한; 기본 12), EXMAX(색칠을 전수로 훑는 수의 상한 q^k; 기본 6000),
# EXD(구별수 색칠을 전수로 훑는 수의 상한; 기본 70000), EXR(그 위의 무작위 개수; 기본 3000)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(MLIST) then MLIST := [4, 5, 6]; fi;
if not IsBound(FAMILIES) then FAMILIES := ["TRI", "KAB"]; fi;
if not IsBound(KABLIST) then KABLIST := [[2, 2], [2, 3], [3, 2], [3, 3], [2, 4], [4, 2]]; fi;
if not IsBound(SAMPLEC) then SAMPLEC := 300; fi;
if not IsBound(KMAXEX) then KMAXEX := 12; fi;
if not IsBound(EXMAX) then EXMAX := 6000; fi;
if not IsBound(EXD) then EXD := 70000; fi;
if not IsBound(EXR) then EXR := 3000; fi;
Reset(GlobalMersenneTwister, 20261227);

TypeSubsets := [[], [1], [2], [3], [1, 2], [1, 3], [2, 3], [1, 2, 3]];
LabelPerms := [[1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1]];
TypePerms := List(LabelPerms, pi -> Concatenation(List([1 .. 8], a -> Position(TypeSubsets, Set(List(TypeSubsets[a], i -> pi[i])))), [9]));

WeakComps := function(total, parts)
  local res, i, rest;
  if parts = 1 then return [[total]]; fi;
  res := [];
  for i in [0 .. total] do
    for rest in WeakComps(total - i, parts - 1) do Add(res, Concatenation([i], rest)); od;
  od;
  return res;
end;

IsCanon := function(nv)
  local p, img, a;
  for p in TypePerms do
    img := ListWithIdenticalEntries(9, 0);
    for a in [1 .. 9] do img[p[a]] := nv[a]; od;
    if img < nv then return false; fi;
  od;
  return true;
end;

BuildRows := function(nv, m)
  local rows, e, cnt, a, j, i;
  e := IdentityMat(m, F);
  rows := [[], [], []];
  cnt := 0;
  for a in [1 .. 8] do
    for j in [1 .. nv[a]] do
      cnt := cnt + 1;
      for i in TypeSubsets[a] do Add(rows[i], e[cnt]); od;
    od;
  od;
  for j in [1 .. nv[9]] do
    Add(rows[1], e[cnt + 1]); Add(rows[2], e[cnt + 2]); Add(rows[3], e[cnt + 1] + e[cnt + 2]);
    cnt := cnt + 2;
  od;
  return rows;
end;

# 구별수 D(Q): Q는 [1..k]에 작용하는 치환군. c색 색칠 가운데 안정자군이 자명한 것이 있는지를 c^k <= EXD이면 전수로, 아니면 무작위 EXR개로 본다.
# 값은 [하한, 상한] 쌍이다(하한은 그보다 작은 색의 색칠을 전수로 모두 훑어 없음을 본 경우에만 오른다).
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
  # 고정되는 점의 색은 안정자군에 영향이 없으므로 움직이는 점들 위의 작용만 본다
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

RunM := function(m)
  local GLm, allv, nv, pos0, Pall, Gam, gensL, gensT, e, vp, cnt, n9, nv8, nvec, rows, S, K, dims, Om, ab, a, b, Zs, PZ, cosets, hom, Analyse;
  GLm := GL(m, 2);
  allv := Elements(F^m);  nv := Length(allv);  pos0 := Position(allv, Zero(F^m));
  gensL := List(GeneratorsOfGroup(GLm), g -> Permutation(g, allv, OnRight));
  Pall := Group(gensL);
  gensT := List([1 .. m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
  Gam := Group(Concatenation(gensL, gensT));
  e := IdentityMat(m, F);
  vp := function(rs)
    if Length(rs) = 0 then return [pos0]; fi;
    return Set(List(Elements(Subspace(F^m, rs)), v -> Position(allv, v)));
  end;
  Om := Difference([1 .. nv], [pos0]);
  cnt := rec(total := 0, trivialK := 0, fix := 0, nonclosed := 0, present := 0, absf0 := 0, absfpos := 0, unresolved := 0);

  Analyse := function(tag, label, K)
    local orbX, orbOm, korb, nfix, Sg, o, clos, ksz, Npart, act, Dinfo, pres, fcount, exh, basis, tr, mask, W, W2, i, fstr, D, verdict,
          cstr, others, lowb, found, allex, q, ex, tot, assign, cls, j, S3;
    cnt.total := cnt.total + 1;
    if Size(K) = Size(Pall) then cnt.trivialK := cnt.trivialK + 1; return; fi;
    orbX := Set(List(Orbits(K, [1 .. nv]), Set));
    orbOm := Filtered(orbX, o -> o <> [pos0]);
    korb := Length(orbOm);
    if Number(orbOm, o -> Length(o) = 1) > 0 then cnt.fix := cnt.fix + 1; return; fi;
    Sg := Gam;
    for o in orbX do Sg := Stabilizer(Sg, o, OnSets); od;
    if Size(Sg) <> Size(K) then cnt.nonclosed := cnt.nonclosed + 1; return; fi;
    ksz := Size(K);
    Npart := Stabilizer(Pall, orbX, OnSetsDisjointSets);
    act := Action(Npart, orbX, OnSets);
    Dinfo := DistInfo(act, Length(orbX));
    pres := false; fcount := 0; exh := false; basis := "";
    if Dinfo[1] >= 3 then
      # D >= 3이면 K-불변 W마다 Stab_A(W)가 N 안에서 K보다 커서 f = 0이고 나타나지 않는다
      exh := true; basis := "D>=3";
    else
      for tr in [1 .. SAMPLEC] do
        if pres then break; fi;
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
        fcount := 0;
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
    if pres then
      verdict := "나타남(c=2)";
      cnt.present := cnt.present + 1;
      cstr := "2";
    else
      if exh and fcount = 0 then verdict := "안나타남f=0"; cnt.absf0 := cnt.absf0 + 1;
      elif exh then verdict := "안나타남f>0"; cnt.absfpos := cnt.absfpos + 1;
      else verdict := "미정(나타남 못 찾음)"; cnt.unresolved := cnt.unresolved + 1; fi;
      # 안정화군이 K인 q색 색칠을 q = L, L+1, L+2에서 찾는다(0은 마지막 부류; L = max(3, D): 안 나타나면 c >= 3이고 c >= D이다)
      others := orbOm;
      lowb := Maximum(3, Dinfo[1]);
      found := false; cstr := "?"; allex := true;
      for q in [lowb .. lowb + 2] do
        if found then break; fi;
        ex := (q^korb <= EXMAX);
        if ex then tot := q^korb; else tot := SAMPLEC * QuoInt(q, 2); fi;
        for tr in [0 .. tot - 1] do
          if found then break; fi;
          if ex then
            assign := List([1 .. korb], i -> (QuoInt(tr, q^(i - 1)) mod q) + 1);
          else
            assign := List([1 .. korb], i -> Random([1 .. q]));
          fi;
          cls := List([1 .. q - 1], j -> Set(Concatenation(List(Filtered([1 .. korb], i -> assign[i] = j), i -> others[i]))));
          if ForAll(cls, x -> Length(x) > 0) then
            S3 := Gam;
            for j in [1 .. q - 1] do
              if Size(S3) > ksz then S3 := Stabilizer(S3, cls[j], OnSets); fi;
            od;
            if Size(S3) = ksz then found := true; fi;
          fi;
        od;
        if found then
          if q = lowb or allex then cstr := Concatenation(String(q), "(정확)");
          else cstr := Concatenation("<=", String(q)); fi;
        else
          if not ex then allex := false; fi;
        fi;
      od;
      if not found then
        if allex then cstr := Concatenation(">", String(lowb + 2));
        else cstr := Concatenation("?(", String(lowb), "~", String(lowb + 2), "색의 무작위 색칠에서 못 찾음)"); fi;
      fi;
    fi;
    Print(tag, " m=", m, " ", label, " |K|=", ksz, " k=", korb, " Omega궤도=", List(orbOm, Length),
          " 닫힘=true 고정벡터=0 f=", fstr, " 근거=", basis, " |N/K|=", Size(act), " D=", D, " c=", cstr, " 판정=", verdict, "\n");
  end;

  if "TRI" in FAMILIES then
    for n9 in [0 .. QuoInt(m, 2)] do
      for nv8 in WeakComps(m - 2 * n9, 8) do
        nvec := Concatenation(nv8, [n9]);
        if IsCanon(nvec) then
          rows := BuildRows(nvec, m);
          S := List(rows, vp);
          K := Stabilizer(Pall, S[1], OnSets);
          K := Stabilizer(K, S[2], OnSets);
          K := Stabilizer(K, S[3], OnSets);
          dims := List(S, x -> LogInt(Length(x), 2));
          Analyse("TRI", Concatenation("n=", String(nvec), " dims=", String(dims)), K);
        fi;
      od;
    od;
    Print("TRI 요약 m=", m, ": 류 ", cnt.total, "개, K=GL ", cnt.trivialK, ", 고정벡터있음 ", cnt.fix, ", 닫히지않음 ", cnt.nonclosed,
          ", 나타남 ", cnt.present, ", 안나타남f=0 ", cnt.absf0, ", 안나타남f>0 ", cnt.absfpos, ", 미정 ", cnt.unresolved, "\n");
  fi;
  if "KAB" in FAMILIES then
    cnt := rec(total := 0, trivialK := 0, fix := 0, nonclosed := 0, present := 0, absf0 := 0, absfpos := 0, unresolved := 0);
    for ab in Filtered(KABLIST, x -> x[1] + x[2] = m) do
      a := ab[1]; b := ab[2];
      Zs := vp(e{[1 .. a]});
      PZ := Stabilizer(Pall, Zs, OnSets);
      cosets := Set(List([1 .. nv], i -> Set(List(Zs, z -> Position(allv, allv[i] + allv[z])))));
      hom := ActionHomomorphism(PZ, cosets, OnSets);
      K := Kernel(hom);
      if Size(K) <> Size(GL(a, 2)) * 2^(a * b) then Print("KAB 위수 불일치 a=", a, " b=", b, "\n"); fi;
      Analyse("KAB", Concatenation("a=", String(a), " b=", String(b)), K);
    od;
    Print("KAB 요약 m=", m, ": 류 ", cnt.total, "개, 고정벡터있음 ", cnt.fix, ", 닫히지않음 ", cnt.nonclosed,
          ", 나타남 ", cnt.present, ", 안나타남f=0 ", cnt.absf0, ", 안나타남f>0 ", cnt.absfpos, ", 미정 ", cnt.unresolved, "\n");
  fi;
end;

for mm in MLIST do RunM(mm); od;
QUIT_GAP(0);
