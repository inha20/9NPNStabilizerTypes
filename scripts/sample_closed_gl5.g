# scripts/sample_closed_gl5.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(5,2)의 닫힌 부분군을 무작위로 모은다(전체 격자 계산이 느려서 쓰는 표본 방법). 닫힌 부분군 = 점 31개의 색칠의 안정자군.
# 닫힌 군은 모두 점의 색칠의 안정자군이거나 닫힌 군의 부분집합 안정자군이거나 닫힌 군 둘의 교집합이라 닫혀 있다. 원천은 다섯 가지이다:
#   sub(무작위 소부분군의 궤도를 합친 색칠), subsp(부분공간 몇 개의 짜임), quad(낮은 차수의 부울 함수), ref(이미 찾은 군의 궤도 하나를 쪼갬), subset(무작위 부분집합),
#   그리고 MEETFRAC가 있으면 meet(이미 찾은 닫힌 군 둘 A, B와 무작위 g의 교집합 A 교 B^g).
# 켤레류는 군의 위수와 궤도 크기·궤도 위 작용의 위수로 거른 뒤 IsConjugate로 가린다. 표본이므로 목록이 완전한지는 scripts/verify_closed_list.g가 따로 확인한다.
# 쓰는 법: gap -q -o 3g -c "SEED := 11; TBUDGET := 900; OUTFILE := \"sample_closed_classes_b5.g\";" scripts/sample_closed_gl5.g < /dev/null
# 바꿀 값: SEED(기본 1), TBUDGET(초; 기본 600), OUTFILE(목록을 적는 파일), INITFILE(이미 있는 목록 파일; 거기서 이어 모은다), MEETFRAC(1..10; 시도 열 번 가운데 meet의 횟수)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
F := GF(2);
if not IsBound(SEED) then SEED := 1; fi;
if not IsBound(TBUDGET) then TBUDGET := 600; fi;
if not IsBound(OUTFILE) then OUTFILE := "sample_closed_classes_b5.g"; fi;
Reset(GlobalMersenneTwister, SEED);
vecs := NormedRowVectors(F^5);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(5, 2)), g -> Permutation(g, vecs, OnRight)));
allpts := [1 .. npts];

# 점 집합의 열(분할의 부류)들의 안정자군(G 안에서 부류를 하나씩 제자리에 두는 원소)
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
nfound := 0;
AddClosed := function(H, s)
  local k, i, hit;
  k := ClKey(H);
  for i in Positions(keys, k) do
    if IsConjugate(G, reps[i], H) then return false; fi;
  od;
  Add(reps, H); Add(keys, k); Add(src, s);
  return true;
end;

# 원소 g의 위수의 약수 d를 무작위로 골라 위수 d인 원소를 만든다
RandElt := function()
  local g, o, d;
  g := Random(G);
  o := Order(g);
  d := Random(DivisorsInt(o));
  return g^(o / d);
end;

# (가) 무작위 소부분군 L의 궤도를 무작위로 q개 부류로 합쳐 칠한 색칠의 안정자군
SampleFromSubgroup := function()
  local k, L, orbs, t, q, assign, cls, i;
  k := Random([1 .. 3]);
  L := Group(List([1 .. k], i -> RandElt()));
  orbs := Orbits(L, allpts);
  t := Length(orbs);
  if t = 1 then return fail; fi;
  q := Random([2 .. Minimum(t, 6)]);
  assign := List([1 .. t], i -> Random([1 .. q]));
  cls := List([1 .. q], j -> Set(Concatenation(List(Filtered([1 .. t], i -> assign[i] = j), i -> orbs[i]))));
  return StabOfClasses(cls);
end;

# (나) 부분공간 몇 개의 짜임: 점을 "어느 부분공간에 드는가"의 꼴로 나눈 색칠의 안정자군
SampleFromSubspaces := function()
  local k, subs, d, basis, sp, memb, pts, patt, key, cls, i, v, bs;
  k := Random([1 .. 4]);
  subs := [];
  for i in [1 .. k] do
    d := Random([1 .. 4]);
    bs := List([1 .. d], j -> Random(F^5));
    sp := Subspace(F^5, bs);
    Add(subs, Set(List(Filtered(Elements(sp), v -> not IsZero(v)), v -> Position(vecs, v))));
  od;
  cls := [];
  for i in subs do Add(cls, i); od;
  return StabOfClasses(cls);
end;

# (다) 낮은 차수의 부울 함수(이차 형식과 일차 항)의 0과 1의 색칠, 둘이면 네 부류
SampleFromQuadratic := function()
  local nf, fa, pairs, vals, p, x, key, cls;
  nf := Random([1, 1, 2]);
  fa := List([1 .. nf], j -> List([1 .. 15], i -> Random([0, 1])));
  pairs := Concatenation(List([1 .. 5], i -> List([i + 1 .. 5], j -> [i, j])));
  vals := [];
  for p in allpts do
    x := List(vecs[p], IntFFE);
    key := List(fa, a -> (Sum([1 .. 10], k -> a[k] * x[pairs[k][1]] * x[pairs[k][2]]) + Sum([1 .. 5], i -> a[10 + i] * x[i])) mod 2);
    Add(vals, key);
  od;
  cls := List(Set(vals), kk -> Filtered(allpts, p -> vals[p] = kk));
  return StabOfClasses(cls);
end;

# (라) 이미 찾은 닫힌 군 H의 한 궤도 O를 H의 무작위 부분군의 궤도 S로 쪼갠 군 Stab_H(S)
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

# (마) 무작위 부분집합(크기 무작위)의 안정자군
SampleSubset := function()
  local sz, S;
  sz := Random([2 .. 15]);
  S := Set(List([1 .. sz], i -> Random(allpts)));
  return StabOfClasses([S]);
end;

# (바) 이미 찾은 닫힌 군 둘 A, B와 무작위 g에 대해 A와 B^g의 교집합(닫힌 군끼리의 교집합은 닫혔다)
SampleMeet := function()
  local A, B, g;
  if Length(reps) < 2 then return fail; fi;
  A := Random(reps); B := Random(reps);
  g := Random(G);
  return Intersection(A, B^g);
end;

if IsBound(INITFILE) then
  Read(INITFILE);
  for gl in CLASSGENS do AddClosed(Group(Concatenation([()], List(gl, l -> PermList(l)))), "init"); od;
  Print("초기 목록 ", Length(reps), "개 읽음\n");
fi;
t0 := Runtime();
nsamp := 0;
lastprint := 0;
cnt := rec(sub := 0, subsp := 0, quad := 0, ref := 0, subset := 0, meet := 0);
while Runtime() - t0 < TBUDGET * 1000 do
  nsamp := nsamp + 1;
  r := Random([1 .. 10]);
  if IsBound(MEETFRAC) and Random([1 .. 10]) <= MEETFRAC then H := SampleMeet(); s := "meet";
  elif r <= 3 then H := SampleFromSubgroup(); s := "sub";
  elif r <= 4 then H := SampleFromSubspaces(); s := "subsp";
  elif r <= 5 then H := SampleFromQuadratic(); s := "quad";
  elif r <= 9 then H := SampleRefine(); s := "ref";
  else H := SampleSubset(); s := "subset"; fi;
  if H = fail then continue; fi;
  if Size(H) = Size(G) then continue; fi;
  if AddClosed(H, s) then
    cnt.(s) := cnt.(s) + 1;
    nfound := nfound + 1;
  fi;
  if nsamp - lastprint >= 2000 then
    lastprint := nsamp;
    Print("표본 ", nsamp, "개 시도, 닫힌 류 ", Length(reps), "개(경로별 새로 찾은 수 ", cnt, "), ", Int((Runtime() - t0) / 1000), "초\n");
  fi;
od;
Print("표본 끝: 시도 ", nsamp, "개, 닫힌 류 ", Length(reps), "개 + G 자신, ", Int((Runtime() - t0) / 1000), "초; 경로별 ", cnt, "\n");
PrintTo(OUTFILE, "CLASSGENS := ", List(reps, H -> List(GeneratorsOfGroup(H), g -> ListPerm(g, 31))), ";\n");
Print("SAVED ", OUTFILE, "\n");
QUIT_GAP(0);
