# scripts/analyze_dist_orbits.g
# 유형마다 정규화군 몫 Ñ 가 K-궤도 집합 𝒪 의 각 Ñ-궤도에 일으키는 군(상)과 그 구별수를 구한다. Claude가 쓴 코드이고 저자 검토 전이다.
#
# 묻는 것: D(Ñ, 𝒪) >= 4 인 유형에서 큰 D 는 어디서 오는가(어떤 궤도의 상군이 S_t, AGL(3,2) 같은 큰 군인가).
# 각 유형에 한 줄:
#   O i m |A| |K| k |Ñ| 이름(Ñ) D_파이프라인 D_독립 | 궤도마다 [차수 상군의 위수 상군의 이름 자연S_t여부 그 궤도만의 D] ... | max_궤도D
# 이름은 |상군| <= NAMELIM 일 때만 GAP 의 StructureDescription 으로 적는다.
# (참고: D(전체) 는 궤도별 D 의 최댓값과 같을 필요가 없다. 한 궤도의 대칭을 다른 궤도의 색칠이 깰 수 있기 때문이다.)
#
# 사용 (저장소 맨 위 폴더에서):
#   gap -q -o 3g -c 'DATAFILE := "typedata_m4.g"; DMIN := 4; Read("scripts/analyze_dist_orbits.g"); QUIT;' < /dev/null
#   선택: DMIN := d (이 값 이상인 D 의 유형만; 기본 4), FROM, TO, NAMELIM := 5000
# 요약은 마지막 줄들에: 처리한 유형 수, D = max_궤도D 인 것의 수, D > max_궤도D 인 것의 수, D < max_궤도D 인 것의 수.

if not IsBound(DMIN) then DMIN := 4; fi;
if not IsBound(NAMELIM) then NAMELIM := 5000; fi;
LIBONLY := true;
Read("scripts/check_D_independent.g");

NameOf := function(g)
  if Size(g) <= NAMELIM then return StructureDescription(g : short); fi;
  return Concatenation("order", String(Size(g)));
end;

OrbitInfo := function(r)
  local n, G, K, N, orbs, Nt, os, o, img, res, inf, natS, name;
  n := 2^r.m;
  G := Group(List(r.gg, PermList));
  if r.kg = [] then K := TrivialSubgroup(G); else K := Subgroup(G, List(r.kg, PermList)); fi;
  if Size(K) = 1 then N := G; else N := Normalizer(G, K); fi;
  orbs := Set(List(Orbits(K, [1..n]), Set));
  Nt := Image(ActionHomomorphism(N, orbs, OnSets));
  os := List(Orbits(Nt, [1..r.k]), ShallowCopy);
  Sort(os, function(a, b) return [Length(a), a[1]] < [Length(b), b[1]]; end);
  inf := [];
  for o in os do
    img := Action(Nt, o);
    res := DistNumberIndep(img, Length(o));
    natS := (Length(o) >= 2) and (Size(img) = Factorial(Length(o)));
    Add(inf, rec(deg := Length(o), ord := Size(img), name := NameOf(img), natS := natS, D := res.D, sizes := List(o, j -> Length(orbs[j]))));
  od;
  return rec(Nt := Nt, inf := inf, name := NameOf(Nt));
end;

nAll := 0; nEq := 0; nGt := 0; nLt := 0; t0 := Runtime();
for ii in [FROM..TO] do
  r := TYPEDATA[ii + 1];
  if r.D < DMIN then continue; fi;
  oi := OrbitInfo(r);
  mx := Maximum(List(oi.inf, x -> x.D));
  nAll := nAll + 1;
  if r.D = mx then nEq := nEq + 1; elif r.D > mx then nGt := nGt + 1; else nLt := nLt + 1; fi;
  Print("O ", r.i, " ", r.m, " ", r.A, " ", r.Ksz, " ", r.k, " ", Size(oi.Nt), " ", oi.name, " ", r.D, " |");
  for x in oi.inf do
    Print(" [", x.deg, " ", x.ord, " ", x.name, " ", When(x.natS, "자연S", "-"), " D=", x.D, " 크기", x.sizes, "]");
  od;
  Print(" | ", mx, "\n");
od;
Print("# 요약: D >= ", DMIN, " 인 유형 ", nAll, "개; D = max_궤도D ", nEq, ", D > max_궤도D ", nGt, ", D < max_궤도D ", nLt,
      ", 시간 ", Int((Runtime() - t0) / 1000), "초\n");
