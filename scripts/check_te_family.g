# scripts/check_te_family.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (20): 명제 TE(차원이 같은 두 부분공간 S1 != S2의 안정자군의 교집합 K = P_{S1} ∩ P_{S2}, A = GL(m,2))의 점검.
# (d, z) = (dim S_i, dim S1 ∩ S2) 가운데 명제 TE가 허용하는 것 전부(d >= 2, z != 1, 0 <= z <= d-1, 2d - z <= m)를 m마다 돈다.
# 줄 "TEF ..."마다 (m, d, z) 하나에 대해 GAP이 정의대로 센 값을 적고 명제의 공식은 비교용 예측으로만 쓴다:
#   |K|와 |P_d| / (S1과 교집합의 차원이 z인 같은 차원 부분공간의 수)의 일치("위수공식"), K의 0이 아닌 벡터 위 궤도 크기와 (i)의 크기의 일치("궤도공식"),
#   닫힘(모든 K-궤도를 집합으로 제자리에 두는 AGL(m,2)의 원소가 K뿐인가), 고정 벡터 수,
#   f = #{K-궤도의 합집합 W (Omega의 부분집합) : Stab_GL(W) = K},
#   |N_GL(K)/K|(K-궤도 분할을 보존하는 GL의 원소 전체를 K로 나눈 값; K가 닫혔으니 정규화군과 같다)와 구별수 D,
#   K-불변 부분공간의 수(K-궤도의 합집합에 0을 더한 것 가운데 부분공간인 것의 수)와 명제 (iv)의 예측,
#   색칠 chi = (S1 - {0}, S2 - Z, 나머지)의 AGL(m,2) 안 안정화군이 K인가(명제 TE (v): 3색이면 된다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 8g scripts/check_te_family.g < /dev/null     (m = 4, ..., 9; 약 30초)
# m 목록을 바꾸려면 -c로 MLIST를 먼저 정한다: gap -q -o 8g -c 'MLIST := [8];' scripts/check_te_family.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(MLIST) then MLIST := [4, 5, 6, 7, 8, 9]; fi;

GB := function(n, k)
  local num, den, i;
  if k < 0 or k > n then return 0; fi;
  num := 1; den := 1;
  for i in [0 .. k - 1] do num := num * (2^(n - i) - 1); den := den * (2^(i + 1) - 1); od;
  return num / den;
end;

DistNumber := function(Q, k)
  local c, f, els;
  els := Filtered(Elements(Q), q -> not IsOne(q));
  for c in [1 .. k] do
    for f in Tuples([1 .. c], k) do
      if ForAll(els, q -> not ForAll([1 .. k], i -> f[i^q] = f[i])) then return c; fi;
    od;
  od;
  return fail;
end;

RunM := function(m)
  local GLm, allv, nv, pos0, Pall, Gam, gensL, gensT, e, vp, d, z, ee, S1, S2, Zs, PS1, K, Nidx, pred, orbX, orbOm, korb,
        Sg, o, clos, nfix, fpos, mask, W, i, Npart, act, D, nsub, T, predsub, C1, C2, Sg3, c3, szOK;
  GLm := GL(m, 2);
  allv := Elements(F^m);  nv := Length(allv);  pos0 := Position(allv, Zero(F^m));
  gensL := List(GeneratorsOfGroup(GLm), g -> Permutation(g, allv, OnRight));
  Pall := Group(gensL);
  gensT := List([1 .. m], i -> Permutation(IdentityMat(m, F)[i], allv, function(v, t) return v + t; end));
  Gam := Group(Concatenation(gensL, gensT));
  e := IdentityMat(m, F);
  vp := function(rows)
    if Length(rows) = 0 then return [pos0]; fi;
    return Set(List(Elements(Subspace(F^m, rows)), v -> Position(allv, v)));
  end;
  for d in [2 .. m - 1] do
    for z in [0 .. d - 1] do
      ee := d - z;
      if z <> 1 and 2 * d - z <= m then
        S1 := vp(e{[1 .. d]});
        S2 := vp(Concatenation(e{[1 .. z]}, e{[d + 1 .. d + ee]}));
        Zs := vp(e{[1 .. z]});
        PS1 := Stabilizer(Pall, S1, OnSets);
        K := Stabilizer(PS1, S2, OnSets);
        Nidx := GB(d, z) * 2^(ee * ee) * GB(m - d, ee);
        szOK := (Size(Pall) / GB(m, d) / Nidx = Size(K));
        orbX := Set(List(Orbits(K, [1 .. nv]), Set));
        orbOm := Filtered(orbX, o -> o <> [pos0]);
        korb := Length(orbOm);
        pred := [2^z * (2^ee - 1), 2^z * (2^ee - 1), 2^z * (2^ee - 1)^2];
        if z > 0 then Add(pred, 2^z - 1); fi;
        if 2 * d - z < m then Add(pred, 2^m - 2^(2 * d - z)); fi;
        Sort(pred);
        Sg := Gam;
        for o in orbX do Sg := Stabilizer(Sg, o, OnSets); od;
        clos := (Size(Sg) = Size(K)) and ForAll(GeneratorsOfGroup(K), g -> g in Sg);
        nfix := Number(orbOm, o -> Length(o) = 1);
        fpos := 0;
        for mask in [0 .. 2^(korb - 1) - 1] do
          W := [];
          for i in [1 .. korb - 1] do if (QuoInt(mask, 2^(i - 1)) mod 2) = 1 then Append(W, orbOm[i]); fi; od;
          if Size(Stabilizer(Pall, Set(W), OnSets)) = Size(K) then fpos := fpos + 1; fi;
        od;
        Npart := Stabilizer(Pall, orbX, OnSetsDisjointSets);
        act := Action(Npart, orbX, OnSets);
        D := DistNumber(act, Length(orbX));
        nsub := 0;
        for mask in [0 .. 2^korb - 1] do
          T := [pos0];
          for i in [1 .. korb] do if (QuoInt(mask, 2^(i - 1)) mod 2) = 1 then Append(T, orbOm[i]); fi; od;
          T := Set(T);
          if 2^Dimension(Subspace(F^m, List(T, i -> allv[i]))) = Length(T) then nsub := nsub + 1; fi;
        od;
        predsub := 6 - Number([z = 0, 2 * d - z = m], x -> x);
        if ee = 1 then predsub := predsub + 1; fi;
        C1 := Difference(S1, [pos0]);
        C2 := Difference(S2, Zs);
        Sg3 := Stabilizer(Gam, C1, OnSets);
        Sg3 := Stabilizer(Sg3, C2, OnSets);
        c3 := (Size(Sg3) = Size(K)) and ForAll(GeneratorsOfGroup(K), g -> g in Sg3);
        Print("TEF m=", m, " d=", d, " z=", z, " e=", ee, " |K|=", Size(K), " 위수공식=", szOK,
              " Omega궤도=", List(orbOm, Length), " 궤도공식=", (SortedList(List(orbOm, Length)) = pred),
              " 닫힘=", clos, " 고정벡터=", nfix, " f=", 2 * fpos, " |N/K|=", Size(act), " (|N|/|K|=", Size(Npart) / Size(K), ")",
              " D=", D, " K-불변부분공간=", nsub, " 예측=", predsub, " 3색칠(S1*,S2-Z,나머지)안정화군=K:", c3, "\n");
      fi;
    od;
  od;
end;

for mm in MLIST do RunM(mm); od;
QUIT_GAP(0);
