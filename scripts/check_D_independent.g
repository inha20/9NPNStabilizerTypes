# scripts/check_D_independent.g
# 구별수 D(Ñ, 𝒪)를 분할 생성기 없이 다시 구해 파이프라인의 D와 견준다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 배경. scripts/compare_c_distinguishing.py 는 D 와 c 를 같은 "분할 조건" 생성기로 구하므로, 그 생성기에 틀이 있으면 둘이 같이 틀릴 수 있다.
#   여기서는 유형(Γ, K)의 생성원만 읽어, 다음을 GAP 의 군 연산(정규화군, 궤도, 안정자)만으로 다시 구한다.
#     N := N_Γ(K),  𝒪 := K-궤도들의 집합,  Ñ := N 이 𝒪 에 일으키는 순열군(핵이 K 가 아니면 K 가 닫히지 않은 것이므로 오류로 센다),
#     D := 𝒪 의 d-색칠 중 Ñ 안정자가 자명한 것이 있는 가장 작은 d.
#   d^k <= LIMIT 이면 d-색칠을 모두 만들어 Ñ 의 궤도 길이가 |Ñ| 인 궤도(정칙 궤도)가 있는지로 정한다(d = 2 는 부분집합과 OnSets).
#   그보다 크면 무작위 색칠을 TRIES 번 시험해 안정자가 자명한 것을 찾는다(찾으면 존재는 확실하다; 못 찾으면 exact := false 로 적는다).
#   색칠의 안정자가 자명한지는 부류별 집합 안정자(OnSets)를 차례로 잡아 본다.
#   작은 d 에서 없음이 모두 열거로 확인된 경우에만 exact = true 이다.
#
# 사용 (저장소 맨 위 폴더에서; 자료 파일은 scripts/dump_to_gap_data.py 로 만든다):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_D_independent.g"); QUIT;' < /dev/null
#   선택: FROM := a; TO := b;  (TYPEDATA 의 0 기준 번호 i 의 구간)   LIMIT := 70000;   TRIES := 3000;
#   LIBONLY := true; 를 먼저 주면 함수(DistNumberIndep 등)만 정의하고 점검 반복은 하지 않는다(다른 스크립트가 읽어 쓴다).
# 출력 줄: I i m |A| |K| k |N| |Ñ| [Ñ 의 𝒪 위 궤도 크기] D_파이프라인 D_독립 exact 판정(= 이면 "같음")
# 마지막에 요약(같음, 다름, exact 가 아닌 것, 핵 오류) 과 시간.
#
# 한계: 정규화군 N 과 K-궤도는 GAP 의 같은 함수(Normalizer, Orbits)에 기댄다. Γ 와 K 는 덤프(scripts/dump_absent_types.g 등)가 만든 생성원을 그대로 읽는다.
#   D=1(Ñ 자명)이면 안 나타나는 유형이 아닐 것이므로 그대로 "다름"으로 적는다.

SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(DATAFILE) then Error("DATAFILE 을 먼저 정한다"); fi;
if not IsBound(LIMIT) then LIMIT := 70000; fi;
if not IsBound(TRIES) then TRIES := 3000; fi;
Read(DATAFILE);
if not IsBound(FROM) then FROM := 0; fi;
if not IsBound(TO) then TO := Length(TYPEDATA) - 1; fi;

When := function(c, a, b) if c then return a; else return b; fi; end;

# d-색칠 chi (길이 k 의 목록) 에 대해 Ñ 안정자가 자명한가
# (색칠의 안정자 = 색깔 부류들의 집합별 안정자의 교집합이므로 부류마다 OnSets 로 차례로 안정자를 잡는다.
#  GAP 의 집합 안정자는 되돌이 탐색을 써서, 색칠의 궤도 전체를 늘어놓는 것보다 큰 군에서 훨씬 빠르다.)
StabTrivial := function(Nt, chi)
  local H, c, S;
  H := Nt;
  for c in Set(chi) do
    S := Filtered([1..Length(chi)], i -> chi[i] = c);
    H := Stabilizer(H, S, OnSets);
    if Size(H) = 1 then return true; fi;
  od;
  return Size(H) = 1;
end;

# 모든 d-색칠을 열거해 정칙 궤도가 있는지 (있으면 그 색칠을, 없으면 fail)
ExhaustiveDist := function(Nt, k, d)
  local sz, cols, orbs, o, S;
  sz := Size(Nt);
  if d = 2 then
    cols := Combinations([1..k]);
    orbs := Orbits(Nt, cols, OnSets);
    for o in orbs do
      if Length(o) = sz then
        S := o[1];
        return List([1..k], i -> When(i in S, 2, 1));
      fi;
    od;
    return fail;
  fi;
  cols := Tuples([1..d], k);
  orbs := Orbits(Nt, cols, Permuted);
  for o in orbs do
    if Length(o) = sz then return o[1]; fi;
  od;
  return fail;
end;


RandomDist := function(Nt, k, d, tries)
  local t, chi;
  for t in [1..tries] do
    chi := List([1..k], i -> Random([1..d]));
    if StabTrivial(Nt, chi) then return chi; fi;
  od;
  return fail;
end;

# 반환: rec(D, exact, w)  (D = 찾은 가장 작은 d; exact = 더 작은 d 가 모두 열거로 배제됨)
DistNumberIndep := function(Nt, k)
  local d, w, exact;
  if Size(Nt) = 1 then return rec(D := 1, exact := true, w := List([1..k], i -> 1)); fi;
  exact := true;
  for d in [2..k] do
    if d^k <= LIMIT then
      w := ExhaustiveDist(Nt, k, d);
      if w <> fail then return rec(D := d, exact := exact, w := w); fi;
    else
      w := RandomDist(Nt, k, d, TRIES);
      if w <> fail then return rec(D := d, exact := exact, w := w); fi;
      exact := false;
    fi;
  od;
  return rec(D := fail, exact := false, w := fail);
end;

CheckOneType := function(r)
  local n, G, K, N, orbs, hom, Nt, res, korb, nt_orbs, ker;
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  if Size(G) <> n * r.A then Error("|Gamma| 불일치 i=", r.i); fi;
  if Size(K) <> r.Ksz then Error("|K| 불일치 i=", r.i); fi;
  if Size(K) = 1 then N := G; else N := Normalizer(G, K); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  if Length(orbs) <> r.k then Error("k 불일치 i=", r.i); fi;
  hom := ActionHomomorphism(N, orbs, OnSets);
  Nt := Image(hom);
  ker := Size(N) / Size(Nt);
  res := DistNumberIndep(Nt, r.k);
  nt_orbs := SortedList(List(Orbits(Nt, [1..r.k]), Length));
  korb := SortedList(List(orbs, Length));
  return rec(i := r.i, m := r.m, A := r.A, Ksz := r.Ksz, k := r.k, Nsz := Size(N), Ntsz := Size(Nt),
             ker := ker, nto := nt_orbs, korb := korb, Dpipe := r.D, Dind := res.D, exact := res.exact);
end;

if not (IsBound(LIBONLY) and LIBONLY) then
  nSame := 0; nDiff := 0; nInexact := 0; nKer := 0; nInexactSame := 0;
  t0 := Runtime();
  for ii in [FROM..TO] do
    rr := CheckOneType(TYPEDATA[ii + 1]);
    if rr.ker <> rr.Ksz then nKer := nKer + 1; fi;
    if rr.Dind = rr.Dpipe then
      if rr.exact then nSame := nSame + 1; else nInexactSame := nInexactSame + 1; fi;
      st := When(rr.exact, "같음", "같음(exact 아님)");
    else
      nDiff := nDiff + 1; st := "다름";
    fi;
    if not rr.exact then nInexact := nInexact + 1; fi;
    Print("I ", rr.i, " ", rr.m, " ", rr.A, " ", rr.Ksz, " ", rr.k, " ", rr.Nsz, " ", rr.Ntsz, " ", rr.nto, " ",
          rr.Dpipe, " ", rr.Dind, " ", rr.exact, " ", st, When(rr.ker <> rr.Ksz, " 핵 오류", ""), "\n");
  od;
  Print("# 요약: 유형 ", TO - FROM + 1, "개 (i = ", FROM, "..", TO, "), 같음(exact) ", nSame, ", 같음(exact 아님) ", nInexactSame,
        ", 다름 ", nDiff, ", exact 아님 ", nInexact, ", 핵 오류 ", nKer, ", 시간 ", Int((Runtime() - t0) / 1000), "초\n");
fi;
