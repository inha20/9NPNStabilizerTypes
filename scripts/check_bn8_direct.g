# scripts/check_bn8_direct.g
# n = 8 의 표본 점검: 유형 (μ, K) 를 B_8 의 부분군 H 로 올려 닫힘과 나타남을 B_8 안에서 정의 그대로 가리고, 유형 쪽(Γ = F_2^m x| A_μ 안)의 판정과 견준다.
# Claude가 쓴 코드이고 저자 검토 전이다. 전체 나열이 아니라 표본이다(n = 8 의 개수에 대한 주장은 하지 않는다).
#
# 구성(노트 3절 "일반 n"의 틀):
#   μ 는 n = 8 개 좌표에 F_2^m 의 0 아닌 벡터를 하나씩 붙인 것(열 cols[i]; 열들이 F_2^m 을 생성)이다. X = (열들)은 m x 8 행렬이고
#   T = ker X(평행이동군; 위수 2^(8-m)), 증후군 s(x) = X x 가 T-잉여류(2^m 개)를 정한다.
#   P_T = {σ in S_8 : σ(T) = T}, B_T = Z_2^8 x| P_T 가 잉여류 위에 일으키는 군 Γ_T(점 2^m 개)이 F_2^m x| A_μ 이다.
#   K <= Γ_T, K ∩ (평행이동군) = 1 이면 H := (B_T 에서 K 의 원상)이고 H ∩ Z_2^8 = T 이다.
# 두 판정:
#   유형 쪽(Γ_T 안, 점 2^m 개): 닫힘 = K 가 모든 K-궤도를 각각 고정하는 Γ_T 의 원소들의 군과 같다. 나타남 = K-궤도의 합집합 Y 가운데 Γ_T 안 Y 의 안정화군이 K 인 것이 있다.
#   B_8 쪽(점 256 개): 닫힘 = H 가 모든 H-궤도를 각각 고정하는 B_8 의 원소들의 군과 같다. 나타남 = H-궤도의 합집합 Y 가운데 B_8 안 Y 의 안정화군이 H 인 것이 있다.
#   안 나타남 = 닫혔고 나타나지 않음. 두 쪽이 같아야 한다.
# K 의 표본: Γ_T 의 무작위 원소 1-2 개가 낳는 군과 그 닫힘(유형 쪽 닫힘)을 시험한다(K ∩ V = 1, K ≠ 1 인 것만; (|K|, K-궤도 길이)가 같은 것은 한 번만).
#
# 사용 (저장소 맨 위 폴더에서):
#   gap -q -o 3g -c 'MUSEL := [1..6]; NSAMP := 60; Read("scripts/check_bn8_direct.g"); QUIT;' < /dev/null
#   무작위 μ 를 더하려면 RANDMU := [m=2 의 개수, m=3 의 개수, m=4 의 개수] 를 준다(손으로 고른 6개 뒤에 붙는다; MUSEL 을 안 주면 모두 시험).
#   노트에 기록한 실행: gap -q -o 3g -c 'RANDMU := [3, 6, 6]; NSAMP := 120; Read("scripts/check_bn8_direct.g"); QUIT;' < /dev/null   (μ 21개, 2분 남짓)
#   선택: MAXK := 12 (K-궤도가 이보다 많으면 나타남 판정을 건너뜀), SEED := 20261226
# 출력: μ 마다 한 줄 머리말(m, 열, |A_μ|, |Γ_T|, |P_T|)과 K 마다 한 줄(|K|, K-궤도 길이, 유형 쪽 닫힘/나타남, B_8 쪽 닫힘/나타남, 일치 여부), 끝에 요약.

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(MAXK) then MAXK := 12; fi;
if not IsBound(NSAMP) then NSAMP := 60; fi;
if not IsBound(SEED) then SEED := 20261226; fi;
Reset(GlobalMersenneTwister, SEED);

When := function(c, a, b) if c then return a; else return b; fi; end;
NB := 8; PTS := 256;
BitsOf := function(x, nb) local b; b := CoefficientsQadic(x, 2); return Concatenation(b, ListWithIdenticalEntries(nb - Length(b), 0)); end;
FromBits := function(b) return Sum([1..Length(b)], i -> b[i] * 2^(i-1)); end;
PermFromX := function(f) return PermList(List([1..PTS], idx -> 1 + f(idx - 1))); end;

# B_8 = 평행이동 e_1 과 S_8(좌표 호환 (1 2), 좌표 순환)이 낳는 군
trB := PermFromX(function(x) local b; b := BitsOf(x, NB); b[1] := (b[1] + 1) mod 2; return FromBits(b); end);
swB := PermFromX(function(x) local b, c; b := BitsOf(x, NB); c := ShallowCopy(b); c[1] := b[2]; c[2] := b[1]; return FromBits(c); end);
cyB := PermFromX(function(x) local b; b := BitsOf(x, NB); return FromBits(Concatenation(b{[2..NB]}, [b[1]])); end);
B8 := Group(trB, swB, cyB);
if Size(B8) <> 2^8 * Factorial(8) then Error("|B_8| 불일치"); fi;
S8 := Group(swB, cyB);
TRANS := List([0..NB-1], i -> PermFromX(function(x) local b; b := BitsOf(x, NB); b[i+1] := (b[i+1] + 1) mod 2; return FromBits(b); end));

# 닫힘과 나타남(군 G 가 점 npts 개 위에 작용; K <= G)
Verdict := function(G, K, npts, maxk)
  local orbs, k, H, o, ksz, t, Y, S, present, idx, i;
  ksz := Size(K);
  orbs := Set(List(Orbits(K, [1..npts]), Set));
  k := Length(orbs);
  H := G;
  for o in orbs do H := Stabilizer(H, o, OnSets); od;
  if Size(H) <> ksz then return rec(closed := false, present := fail, k := k, hsz := Size(H), orbl := SortedList(List(orbs, Length))); fi;
  if k > maxk then return rec(closed := true, present := "건너뜀", k := k, hsz := ksz, orbl := SortedList(List(orbs, Length))); fi;
  present := false;
  for t in [0 .. 2^(k-1) - 1] do
    idx := Filtered([2..k], i -> (QuoInt(t, 2^(i-2)) mod 2) = 1);
    if Length(idx) = 0 then continue; fi;
    Y := Union(orbs{idx});
    S := Stabilizer(G, Y, OnSets);
    if Size(S) = ksz then present := true; break; fi;
  od;
  return rec(closed := true, present := present, k := k, hsz := ksz, orbl := SortedList(List(orbs, Length)));
end;

# μ 하나(열 cols: 길이 8, 값은 [1..2^m-1])
RunMu := function(m, cols, nsamp)
  local colbits, syn, Tset, PT, BT, blocks, phi, Gam, Vt, Kdone, key, cnt, i, g, h, K, Kh, vt, vb, H, key2, tries, nsame, ndiff, nclosed, nabsent, nskip, hdr, okK,
        Z, seen, res, Hb, ksz, Hclos, typeAbs, bnAbs, line, trT, genGam;
  colbits := List(cols, c -> BitsOf(c, m));
  syn := function(x)
    local b, s, i;
    b := BitsOf(x, NB); s := ListWithIdenticalEntries(m, 0);
    for i in [1..NB] do if b[i] = 1 then s := List([1..m], j -> (s[j] + colbits[i][j]) mod 2); fi; od;
    return FromBits(s);
  end;
  if Length(Set(List(colbits, c -> c))) < 1 then Error("열 오류"); fi;
  # 열들이 F_2^m 을 생성하는가(증후군 사상이 전사)
  if Length(Set(List([0..PTS-1], syn))) <> 2^m then Error("열이 F_2^m 을 생성하지 않는다"); fi;
  Tset := Filtered([0..PTS-1], x -> syn(x) = 0) + 1;
  PT := Stabilizer(S8, Tset, OnSets);
  BT := Group(Concatenation(GeneratorsOfGroup(PT), TRANS));
  blocks := List([0..2^m-1], s -> Filtered([1..PTS], idx -> syn(idx - 1) = s));
  phi := ActionHomomorphism(BT, blocks, OnSets, "surjective");
  Gam := Image(phi);
  trT := List(TRANS, t -> Image(phi, t));
  Vt := Group(trT);
  if Size(Vt) <> 2^m then Error("평행이동군의 위수가 2^m 이 아니다"); fi;
  Print("MU m=", m, " 열=", cols, " |P_T|=", Size(PT), " |B_T|=", Size(BT), " |Γ_T|=", Size(Gam), " |A_μ|=", Size(Gam) / 2^m, " |ker φ|=", Size(BT) / Size(Gam), "\n");
  seen := []; nsame := 0; ndiff := 0; nclosed := 0; nabsent := 0; nskip := 0;
  for tries in [1 .. 40 * nsamp] do
    if Length(seen) >= nsamp then break; fi;
    g := Random(Gam);
    if Random([1..3]) = 1 then K := Group(g); else h := Random(Gam); K := Group(g, h); fi;
    if Size(K) = 1 then continue; fi;
    # K 의 유형 쪽 닫힘을 취한 군
    Kh := Gam;
    for Z in Set(List(Orbits(K, [1..2^m]), Set)) do Kh := Stabilizer(Kh, Z, OnSets); od;
    if Random([1..2]) = 1 then K := Kh; fi;       # 닫힌 군도, 닫히지 않은 군도 시험한다
    if Size(K) = 1 then continue; fi;
    if Size(Intersection(K, Vt)) <> 1 then continue; fi;
    key := [Size(K), SortedList(List(Orbits(K, [1..2^m]), Length)), Size(Kh) = Size(K)];
    if key in seen then continue; fi;
    Add(seen, key);
    H := PreImage(phi, K);
    vt := Verdict(Gam, K, 2^m, MAXK);
    vb := Verdict(B8, H, PTS, MAXK);
    if vt.closed then nclosed := nclosed + 1; fi;
    if vt.closed and vt.present = false then nabsent := nabsent + 1; fi;
    okK := (vt.closed = vb.closed) and (vt.present = vb.present);
    if vt.present = "건너뜀" or vb.present = "건너뜀" then nskip := nskip + 1; okK := (vt.closed = vb.closed); fi;
    if okK then nsame := nsame + 1; else ndiff := ndiff + 1; fi;
    Print("  K |K|=", Size(K), " |H|=", Size(H), " K-궤도 ", vt.orbl, " k=", vt.k, " | 유형: 닫힘=", vt.closed, " 나타남=", vt.present, " | B8: 닫힘=", vb.closed, " 나타남=", vb.present,
          When(vb.closed, "", Concatenation(" (닫힘 군 위수 ", String(vb.hsz), ")")), " | ", When(okK, "일치", "불일치!"), "\n");
  od;
  Print("MUSUM m=", m, " 열=", cols, " 표본 K ", Length(seen), "개: 일치 ", nsame, ", 불일치 ", ndiff, ", 닫힌 ", nclosed, ", 안 나타나는 ", nabsent, ", 나타남 판정 건너뜀 ", nskip, "\n");
  return rec(n := Length(seen), same := nsame, diff := ndiff, closed := nclosed, absent := nabsent, skip := nskip);
end;

MUS := [
  [4, [1, 3, 5, 7, 9, 11, 13, 15]],      # F_2^4 의 비초평면 8 벡터 (T = RM(1,3), |A_μ| = 1344)
  [3, [1, 2, 3, 4, 5, 6, 7, 1]],         # 7 벡터와 한 벡터 중복
  [3, [1, 1, 2, 2, 4, 4, 7, 7]],         # 틀(합이 0 인 네 벡터)을 둘씩
  [3, [1, 2, 4, 7, 3, 5, 6, 1]],         # 다른 모양
  [2, [1, 1, 1, 2, 2, 2, 3, 3]],         # m = 2
  [4, [1, 2, 4, 8, 3, 5, 6, 7]]          # m = 4 의 다른 μ
];
# 무작위 μ 를 더한다: RANDMU := [개수 m=2, 개수 m=3, 개수 m=4] (시드 고정). 열은 [1..2^m-1] 에서 8 개를 중복 허용으로 뽑되 F_2^m 을 생성해야 한다.
RandomColumns := function(mm)
  local cc, sp;
  repeat
    cc := SortedList(List([1..8], i -> Random([1 .. 2^mm - 1])));
    sp := Length(Set(List(Tuples([0,1], 8), b -> FromBits(List([1..mm], j -> Sum([1..8], i -> b[i] * BitsOf(cc[i], mm)[j]) mod 2)))));
  until sp = 2^mm;
  return cc;
end;
if IsBound(RANDMU) then
  for ii in [1..3] do
    for jj in [1..RANDMU[ii]] do
      cc := RandomColumns(ii + 1);
      if not [ii + 1, cc] in MUS then Add(MUS, [ii + 1, cc]); fi;
    od;
  od;
fi;
if not IsBound(MUSEL) then MUSEL := [1..Length(MUS)]; fi;
tot := rec(n := 0, same := 0, diff := 0, closed := 0, absent := 0, skip := 0);
t0 := Runtime();
for ii in MUSEL do
  rr := RunMu(MUS[ii][1], MUS[ii][2], NSAMP);
  tot.n := tot.n + rr.n; tot.same := tot.same + rr.same; tot.diff := tot.diff + rr.diff; tot.closed := tot.closed + rr.closed; tot.absent := tot.absent + rr.absent; tot.skip := tot.skip + rr.skip;
od;
Print("# 요약: μ ", Length(MUSEL), "개, 표본 K ", tot.n, "개: 일치 ", tot.same, ", 불일치 ", tot.diff, ", 닫힌 ", tot.closed, ", 안 나타나는 ", tot.absent, ", 나타남 건너뜀 ", tot.skip, ", 시간 ", Int((Runtime() - t0) / 1000), "초\n");
