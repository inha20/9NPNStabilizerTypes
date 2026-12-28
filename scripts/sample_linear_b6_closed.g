# scripts/sample_linear_b6_closed.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16): GL(6,2)의 점에서 닫힌 부분군을 무작위로 모은다(전수 열거가 아니라 표본이다; 일반 주장을 시험하는 용도이다).
#   점에서 닫힌 군은 점의 색칠(집합의 분할)의 안정자군과 같다. 표본은 다섯 경로이다: 무작위 작은 부분군의 궤도를 몇 부류로 묶은 색칠(sub), 무작위 부분공간 몇 개를 묶는 색칠(subsp), 무작위 이차식의 값으로 가른 색칠(quad), 이미 모은 군 안에서 한 궤도의 부분집합을 고정(ref), 두 군의 교(meet). 닫힌 군끼리의 교와 닫힌 군과 집합의 안정자군의 교는 닫혀 있다.
#   G = GL(6,2) 자신은 뺀다. 궤도 수가 KMAX를 넘는 군도 뺀다. 켤레류는 서명(위수와 궤도별 [길이, 작용군의 위수])으로 거르고 IsConjugate로 가른다.
# 옵션: SEED(기본 1; GlobalMersenneTwister의 시작값), NSAMP(시도 수; 없으면 TBUDGET만 쓴다), TBUDGET(초; 기본 600), KMAX(궤도 수의 상한; 기본 14), OUTFILE(기본 "b6_samples.g"; 점 순열의 생성원 목록 CLASSGENS를 쓴다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 6g -c "SEED := 11; NSAMP := 96606; TBUDGET := 3000; KMAX := 14; OUTFILE := \"b6_samples.g\";" scripts/sample_linear_b6_closed.g < /dev/null
#   (노트의 표본은 같은 SEED와 KMAX로 TBUDGET := 900만 주어 900초에 시도 96606번째에서 멈춘 것이다. 위 명령(NSAMP := 96606)으로 다시 돌려 바이트까지 같은 표본 파일을 얻었다; 노트 (16)의 계산 3.)

SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
if not IsBound(SEED) then SEED := 1; fi;
if not IsBound(TBUDGET) then TBUDGET := 600; fi;
if not IsBound(KMAX) then KMAX := 14; fi;
if not IsBound(OUTFILE) then OUTFILE := "b6_samples.g"; fi;
MD := 6;
F := GF(2);
Reset(GlobalMersenneTwister, SEED);
vecs := NormedRowVectors(F^MD);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
allpts := [1 .. npts];
StabOfClasses := function(cls)
  local st, c;
  st := G;
  for c in SortedList(cls) do
    if Size(st) > 1 and Length(c) > 0 and Length(c) < npts then st := Stabilizer(st, c, OnSets); fi;
  od;
  return st;
end;
ClKey := function(H)
  local orbs;
  orbs := Orbits(H, allpts);
  return [Size(H), SortedList(List(orbs, o -> [Length(o), Size(Action(H, o))]))];
end;
reps := [];  keys := [];  src := [];
AddClosed := function(H, s)
  local k, i;
  k := ClKey(H);
  for i in Positions(keys, k) do
    if IsConjugate(G, reps[i], H) then return false; fi;
  od;
  Add(reps, H); Add(keys, k); Add(src, s);
  return true;
end;
RandElt := function()
  local g, o, d;
  g := Random(G);
  o := Order(g);
  d := Random(DivisorsInt(o));
  return g^(o / d);
end;
SampleFromSubgroup := function()
  local k, L, orbs, t, q, assign, cls, i;
  k := Random([1 .. 3]);
  L := Group(List([1 .. k], i -> RandElt()));
  orbs := Orbits(L, allpts);
  t := Length(orbs);
  if t = 1 or t > 40 then return fail; fi;
  q := Random([2 .. Minimum(t, 6)]);
  assign := List([1 .. t], i -> Random([1 .. q]));
  cls := List([1 .. q], j -> Set(Concatenation(List(Filtered([1 .. t], i -> assign[i] = j), i -> orbs[i]))));
  return StabOfClasses(cls);
end;
SampleFromSubspaces := function()
  local k, subs, d, sp, cls, i, bs;
  k := Random([1 .. 4]);
  subs := [];
  for i in [1 .. k] do
    d := Random([1 .. 5]);
    bs := List([1 .. d], j -> Random(F^MD));
    sp := Subspace(F^MD, bs);
    Add(subs, Set(List(Filtered(Elements(sp), v -> not IsZero(v)), v -> Position(vecs, v))));
  od;
  return StabOfClasses(subs);
end;
SampleFromQuadratic := function()
  local nf, fa, pairs, vals, p, x, key, cls;
  nf := Random([1, 1, 2]);
  fa := List([1 .. nf], j -> List([1 .. 21], i -> Random([0, 1])));
  pairs := Concatenation(List([1 .. MD], i -> List([i + 1 .. MD], j -> [i, j])));
  vals := [];
  for p in allpts do
    x := List(vecs[p], IntFFE);
    key := List(fa, a -> (Sum([1 .. 15], k -> a[k] * x[pairs[k][1]] * x[pairs[k][2]]) + Sum([1 .. MD], i -> a[15 + i] * x[i])) mod 2);
    Add(vals, key);
  od;
  cls := List(Set(vals), kk -> Filtered(allpts, p -> vals[p] = kk));
  return StabOfClasses(cls);
end;
SampleRefine := function()
  local H, orbs, O, M, p, S, k, i;
  if Length(reps) = 0 then return fail; fi;
  H := Random(reps);
  if Size(H) = 1 then return fail; fi;
  orbs := Filtered(Orbits(H, allpts), o -> Length(o) > 1);
  if Length(orbs) = 0 then return fail; fi;
  O := Random(orbs);
  k := Random([1 .. 3]);
  M := Group(List([1 .. k], i -> Random(H)^Random([1 .. 3])));
  p := Random(O);
  S := Set(Orbit(M, p));
  if Length(S) = Length(O) then
    S := Set(Orbit(Group(List([1 .. k], i -> Random(H))), p));
    if Length(S) = Length(O) then return fail; fi;
  fi;
  return Stabilizer(H, S, OnSets);
end;
SampleMeet := function()
  local A, B, g;
  if Length(reps) < 2 then return fail; fi;
  A := Random(reps); B := Random(reps);
  g := Random(G);
  return Intersection(A, B^g);
end;
t0 := Runtime();
nsamp := 0; lastprint := 0;
cnt := rec(sub := 0, subsp := 0, quad := 0, ref := 0, meet := 0);
while Runtime() - t0 < TBUDGET * 1000 and (not IsBound(NSAMP) or nsamp < NSAMP) do
  nsamp := nsamp + 1;
  r := Random([1 .. 10]);
  if r <= 2 then H := SampleFromSubgroup(); s := "sub";
  elif r <= 4 then H := SampleFromSubspaces(); s := "subsp";
  elif r <= 6 then H := SampleFromQuadratic(); s := "quad";
  elif r <= 8 then H := SampleRefine(); s := "ref";
  else H := SampleMeet(); s := "meet"; fi;
  if H = fail then continue; fi;
  if Size(H) = Size(G) then continue; fi;
  k := Length(Orbits(H, allpts));
  if k > KMAX then continue; fi;
  if AddClosed(H, s) then cnt.(s) := cnt.(s) + 1; fi;
  if nsamp - lastprint >= 200 then
    lastprint := nsamp;
    Print("표본 ", nsamp, "개 시도, 류 ", Length(reps), "개(경로별 ", cnt, "), ", Int((Runtime() - t0) / 1000), "초\n");
  fi;
od;
Print("표본 끝: 시도 ", nsamp, "개, 류 ", Length(reps), "개, ", Int((Runtime() - t0) / 1000), "초; 경로별 ", cnt, "\n");
PrintTo(OUTFILE, "CLASSGENS := ", List(reps, H -> List(GeneratorsOfGroup(H), g -> ListPerm(g, npts))), ";\n");
Print("SAVED ", OUTFILE, "\n");
QUIT_GAP(0);
