# scripts/check_c_independent.g
# c(A, K) 의 값(파이프라인의 c)을 분할·SAT 없이 GAP 의 집합 안정자만으로 다시 확인한다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 정의: c = K-궤도의 d-색칠 chi 가운데 점 위 함수의 Gamma-안정화군이 정확히 K 인 것이 있는 가장 작은 d.
# 확인하는 것 (파이프라인의 값을 c0 라 하자):
#   상계: c0 색으로 안정화군이 K 인 색칠이 있다(찾으면 확실하다).
#   하계: (c0 - 1) 색으로는 그런 색칠이 없다(모든 색칠을 열거해 확인; (c0-1)^k > LIMIT 이면 건너뛰고 적는다).
#   둘 다 되면 c = c0 가 정의 그대로 확인된 것이다(c0 = 3 이면 하계는 모든 2-색칠이 안정화군 > K 라는 것이다).
# 색칠의 안정화군 = 색 부류마다 점집합의 OnSets 안정자를 Gamma 에서 차례로 잡은 것이다(K 를 늘 포함하므로 위수가 |K| 가 되면 멈춘다).
# 열거는 정규화군 몫 Ñ 의 궤도 대표만 시험한다: g 가 N_Gamma(K) 의 원소이면 chi^g 도 K-불변이고 안정화군이 켤레라서 "안정화군 = K"가 Ñ-불변이기 때문이다.
# (d^k > LIMIT 이면 상계는 무작위 색칠 TRIES 번으로 찾는다.)
#
# 사용 (저장소 맨 위 폴더에서; 자료 파일은 scripts/dump_to_gap_data.py 로 만든다):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; Read("scripts/check_c_independent.g"); QUIT;' < /dev/null
#   선택: FROM := a; TO := b;  LIMIT := 70000;  TRIES := 3000;
# 출력 줄: C i m |A| |K| k |Ñ| c_파이프라인 상계(찾음/못찾음/열거) 하계(없음 확인/있음/건너뜀) 판정
# 마지막에 요약.  한계: 정규화군과 K-궤도는 GAP 의 Normalizer, Orbits 에 기댄다. 덤프가 낸 Gamma 와 K 의 생성원을 그대로 읽는다.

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

# chi: 길이 k 의 색 목록 (K-궤도마다). Gamma-안정화군의 위수가 ksz 인가.
ExactColoring := function(G, orbs, chi, ksz)
  local H, c, idx, S;
  H := G;
  for c in Set(chi) do
    idx := Filtered([1..Length(chi)], j -> chi[j] = c);
    S := Union(orbs{idx});
    H := Stabilizer(H, S, OnSets);
    if Size(H) = ksz then return true; fi;
  od;
  return Size(H) = ksz;
end;

# d 색으로 안정화군이 K 인 색칠 찾기. 반환 rec(found, chi, exhaustive)
FindExact := function(G, Nt, orbs, ksz, k, d)
  local cols, os, o, chi, S, t;
  if d = 1 then
    return rec(found := (Size(G) = ksz), chi := fail, exhaustive := true);
  fi;
  if d^k <= LIMIT then
    if d = 2 then
      os := Orbits(Nt, Combinations([1..k]), OnSets);
      for o in os do
        S := o[1];
        chi := List([1..k], i -> When(i in S, 2, 1));
        if ExactColoring(G, orbs, chi, ksz) then return rec(found := true, chi := chi, exhaustive := true); fi;
      od;
    else
      os := Orbits(Nt, Tuples([1..d], k), Permuted);
      for o in os do
        chi := o[1];
        if ExactColoring(G, orbs, chi, ksz) then return rec(found := true, chi := chi, exhaustive := true); fi;
      od;
    fi;
    return rec(found := false, chi := fail, exhaustive := true);
  fi;
  for t in [1..TRIES] do
    chi := List([1..k], i -> Random([1..d]));
    if ExactColoring(G, orbs, chi, ksz) then return rec(found := true, chi := chi, exhaustive := false); fi;
  od;
  return rec(found := false, chi := fail, exhaustive := false);
end;

CheckOneC := function(r)
  local n, G, K, N, orbs, Nt, ub, lb, c0, st, ubs, lbs, ksz;
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  ksz := Size(K);
  if ksz <> r.Ksz then Error("|K| 불일치 i=", r.i); fi;
  if ksz = 1 then N := G; else N := Normalizer(G, K); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  c0 := r.c;
  ub := FindExact(G, Nt, orbs, ksz, r.k, c0);
  if (c0 - 1)^r.k <= LIMIT or c0 - 1 = 1 then
    lb := FindExact(G, Nt, orbs, ksz, r.k, c0 - 1);
  else
    lb := rec(found := false, chi := fail, exhaustive := false);
  fi;
  ubs := When(ub.found, When(ub.exhaustive, "찾음(열거)", "찾음(무작위)"), When(ub.exhaustive, "없음(열거)", "못찾음"));
  lbs := When(lb.found, "있음", When(lb.exhaustive, "없음 확인", "건너뜀"));
  if lb.found then st := "다름(c 가 더 작다)";
  elif not ub.found then st := "다름 또는 미확인(상계)";
  elif not lb.exhaustive then st := "상계만";
  else st := "같음"; fi;
  return rec(i := r.i, m := r.m, A := r.A, Ksz := ksz, k := r.k, Nt := Size(Nt), c := c0, ubs := ubs, lbs := lbs, st := st);
end;

cnt := rec(same := 0, diff := 0, ubonly := 0);
t0 := Runtime();
for ii in [FROM..TO] do
  rr := CheckOneC(TYPEDATA[ii + 1]);
  if rr.st = "같음" then cnt.same := cnt.same + 1;
  elif rr.st = "상계만" then cnt.ubonly := cnt.ubonly + 1;
  else cnt.diff := cnt.diff + 1; fi;
  Print("C ", rr.i, " ", rr.m, " ", rr.A, " ", rr.Ksz, " ", rr.k, " ", rr.Nt, " ", rr.c, " ", rr.ubs, " ", rr.lbs, " ", rr.st, "\n");
od;
Print("# 요약: 유형 ", TO - FROM + 1, "개 (i = ", FROM, "..", TO, "), 같음 ", cnt.same, ", 상계만 ", cnt.ubonly, ", 다름·미확인 ", cnt.diff,
      ", 시간 ", Int((Runtime() - t0) / 1000), "초\n");
