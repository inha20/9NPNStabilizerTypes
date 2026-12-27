# scripts/check_pstar_tensor_family.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (21): 텐서 족 K = G (x) H (V = U (x) W, dim U = r, dim W = n, m = r n, A = GL(m,2))의 점검.
# 모드 1은 G = GL(r,2) 고정이고 H는 GL(n,2)의 부분군 켤레류 대표원 전부이다. 모드 2는 G와 H가 각각 GL(r,2), GL(n,2)의 켤레류 대표원 전부를 달린다.
# 켤레류는 (|H|, 점 위 궤도 길이, 초평면 위 궤도 길이)로 정렬한다. G = GL(r,2)이면 GL(U)-궤도는 행렬의 행공간이 정하므로
# K-궤도는 H-궤도 위에서 W의 0 아닌 부분공간(차원 r 이하)에 대응한다. 정리 CE의 K는 n = 2, G = GL(r,2), H = <swap> 인 경우이다.
# 줄 "TNS ..."마다 (G, H) 하나에 대해 K-궤도 수 k와 크기, 닫힘(모든 K-궤도를 집합으로 제자리에 두는 GL(m,2)의 원소가 K뿐인가), 고정벡터 수,
# f(K) > 0 여부(K-궤도의 합집합 W 가운데 Stab_GL(W) = K 인 것이 있는가)를 적는다. 닫혔고 고정벡터가 없고 f(K) = 0이면
# |N_A(K)/K|, 구별수 D, 최소 색 수 c를 더한다. c는 K-궤도(AGL(m,2)의 점 위, 0 포함)를 정확히 c'개 부류로 묶는 분할을
# c' = D, D+1, ... 순으로 시험해 AGL(m,2) 안의 안정화군이 K인 분할이 처음 나오는 c'이다. k가 KMAX를 넘는 (G, H)는 건너뛴다(줄에 적는다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 6g scripts/check_pstar_tensor_family.g < /dev/null
# 경우 [r, n, 모드]를 바꾸려면 -c 'CASES := [[2, 3, 1]]; Read("scripts/check_pstar_tensor_family.g");'처럼 CASES를 먼저 정한다.
# 정하지 않으면 [[3, 2, 2], [4, 2, 1], [2, 3, 1], [3, 3, 1], [2, 2, 1]]이다. KMAX도 같은 방식으로 정할 수 있다(기본 9).
# 끝의 "부록" 줄은 GL(4,2)의 부분군 켤레류 가운데 위수 6이고 0이 아닌 벡터 15개 위 궤도 길이가 3, 3, 3, 6인 것의 수를 센다.
# 대각 GL(2,2) = {g (+) g}가 그런 군이고(노트 (20)의 명제 DG, r = 2), 류가 하나뿐이면 노트 3절 (7)의 m = 4 표에서
# (|A|, |K|, k) = (20160, 6, 5)인 유형과 같은 군이다.
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(CASES) then CASES := [[3, 2, 2], [4, 2, 1], [2, 3, 1], [3, 3, 1], [2, 2, 1]]; fi;
if not IsBound(KMAX) then KMAX := 9; fi;
F := GF(2);

FindPartition := function(kx, c, test)
  local cur, found, rec_;
  cur := List([1..c], i -> []);  found := fail;
  rec_ := function(i, used)
    local j;
    if found <> fail then return; fi;
    if kx - i + 1 < c - used then return; fi;
    if i > kx then
      if used = c and test(cur) then found := List(cur, ShallowCopy); fi;
      return;
    fi;
    for j in [1..Minimum(used + 1, c)] do
      Add(cur[j], i);
      if j = used + 1 then rec_(i+1, used+1); else rec_(i+1, used); fi;
      Remove(cur[j]);
      if found <> fail then return; fi;
    od;
  end;
  rec_(1, 0);
  return found;
end;

DistNumber := function(Q, k)
  local c, f, els;
  els := Filtered(Elements(Q), q -> not IsOne(q));
  for c in [1..k] do
    for f in Tuples([1..c], k) do
      if ForAll(els, q -> not ForAll([1..k], i -> f[i^q] = f[i])) then return c; fi;
    od;
  od;
  return fail;
end;

ClassLabel := function(H, n)
  local pts, op, oh;
  pts := Filtered(Elements(F^n), v -> not IsZero(v));
  op := Orbits(H, pts, OnRight);
  oh := Orbits(H, pts, function(v, h) return v * TransposedMat(h^-1); end);
  return [Size(H), SortedList(List(op, Length)), SortedList(List(oh, Length))];
end;

RunTensor := function(r, n, mode)
  local classesG, labelsG, idxG, cg, Gs, gensG, m, allv, pos0, Om, G, P, gensL, gensT, Gam, gensU, classes, labels, idx, cl, H, lab, gens, KP, orbK, k,
        S, o, closed, fix, good, mask, W, i, N, orbX, kx, imgs, Q, D, c, found, test, head;
  m := r*n;
  allv := Elements(F^m);  pos0 := Position(allv, Zero(F^m));
  Om := Filtered(allv, v -> not IsZero(v));
  G := GL(m, 2);
  P := Group(List(GeneratorsOfGroup(G), g -> Permutation(g, Om, OnRight)));
  gensL := List(GeneratorsOfGroup(G), g -> Permutation(g, allv, OnRight));
  gensT := List([1..m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
  Gam := Group(Concatenation(gensL, gensT));
  if mode = 1 then
    classesG := [GL(r, 2)];  labelsG := [ClassLabel(GL(r, 2), r)];
  else
    classesG := List(ConjugacyClassesSubgroups(GL(r, 2)), Representative);
    labelsG := List(classesG, G -> ClassLabel(G, r));
  fi;
  idxG := [1..Length(classesG)];  SortBy(idxG, i -> labelsG[i]);
  classes := List(ConjugacyClassesSubgroups(GL(n, 2)), Representative);
  labels := List(classes, H -> ClassLabel(H, n));
  idx := [1..Length(classes)];  SortBy(idx, i -> labels[i]);
  Print("TNS r=", r, " n=", n, " 모드=", mode, " m=", m, " |GL(m,2)|=", Size(P), " G의 켤레류 ", Length(classesG), "개, H의 켤레류 ", Length(classes), "개\n");
  for cg in idxG do
  gensU := List(GeneratorsOfGroup(classesG[cg]), g -> KroneckerProduct(g, IdentityMat(n, F)));
  for cl in idx do
    H := classes[cl];  lab := labels[cl];
    gens := Concatenation(gensU, List(GeneratorsOfGroup(H), h -> KroneckerProduct(IdentityMat(r, F), h)));
    KP := Group(List(gens, g -> Permutation(g, Om, OnRight)), ());
    orbK := List(Orbits(KP, [1..Length(Om)]), Set);
    SortBy(orbK, o -> [Length(o), o[1]]);
    k := Length(orbK);
    head := Concatenation("TNS r=", String(r), " n=", String(n), " G=", String(labelsG[cg]), " H=", String(lab), " |K|=", String(Size(KP)), " k=", String(k),
                          " 궤도(길이, 개수)=", String(Collected(List(orbK, Length))));
    if k > KMAX then Print(head, " (k > KMAX, 건너뜀)\n"); continue; fi;
    S := P;
    for o in orbK do S := Stabilizer(S, o, OnSets); if Size(S) = Size(KP) then break; fi; od;
    closed := (Size(S) = Size(KP));
    if not closed then Print(head, " 닫힘=false |폐포|/|K|=", Size(S) / Size(KP), "\n"); continue; fi;
    fix := Filtered([1..Length(Om)], i -> ForAll(GeneratorsOfGroup(KP), g -> i^g = i));
    good := false;
    for mask in [0 .. 2^(k-1) - 1] do
      W := [];
      for i in [1..k-1] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbK[i]); fi; od;
      if Size(Stabilizer(P, Set(W), OnSets)) = Size(KP) then good := true; break; fi;
    od;
    Print(head, " 닫힘=true 고정벡터=", Length(fix), " f>0=", good);
    if (not good) and Length(fix) = 0 then
      N := Normalizer(P, KP);
      orbX := Concatenation([[pos0]], List(orbK, o -> List(o, j -> Position(allv, Om[j]))));
      kx := Length(orbX);
      imgs := List(GeneratorsOfGroup(N), g -> PermList(List([1..k], i -> First([1..k], j -> orbK[i][1]^g in orbK[j]))));
      Q := Group(imgs, ());
      D := DistNumber(Q, k);
      test := function(Pt)
        local B, Sg;
        Sg := Gam;
        for B in Pt do
          Sg := Stabilizer(Sg, Set(Concatenation(orbX{B})), OnSets);
          if Size(Sg) = Size(KP) then return true; fi;
        od;
        return Size(Sg) = Size(KP);
      end;
      c := fail;
      for i in [Maximum(D, 2) .. kx] do
        found := FindPartition(kx, i, test);
        if found <> fail then c := i; break; fi;
      od;
      Print("  |N_A(K)/K|=", Size(N) / Size(KP), " D=", D, " c=", c, " c-D=", c - D);
    fi;
    Print("\n");
  od;
  od;
end;

for cs in CASES do RunTensor(cs[1], cs[2], cs[3]); od;
Om4 := Filtered(Elements(F^4), v -> not IsZero(v));
cnt := 0;
for cc in ConjugacyClassesSubgroups(GL(4, 2)) do
  HH := Representative(cc);
  if Size(HH) = 6 and SortedList(List(Orbits(HH, Om4, OnRight), Length)) = [3, 3, 3, 6] then cnt := cnt + 1; fi;
od;
Kd := Group(List(GeneratorsOfGroup(GL(2, 2)), g -> DirectSumMat(g, g)));
Print("TNS 부록: GL(4,2)의 위수 6이고 궤도 길이가 3, 3, 3, 6인 부분군 켤레류 ", cnt, "개; 대각 GL(2,2)의 위수 ", Size(Kd),
      ", 궤도 ", SortedList(List(Orbits(Kd, Om4, OnRight), Length)), "\n");
QUIT_GAP(0);
