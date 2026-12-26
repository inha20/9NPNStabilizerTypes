# scripts/check_pstar_setstab.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (14): K ≤ A ≤ GL(m,2), K 의 고정점이 0 하나뿐이고 A 가 닫혔을 때 다음 순열군 문장 P* 를 검사한다.
#   P*: K 가 닫혔고(K 의 궤도를 모두 제자리에 두는 A 의 원소가 K 뿐) N_A(K) = K 이면, Ω = F_2^m \ {0} 의 K-불변 부분집합 W 로 Stab_A(W) = K 인 것이 있다.
# (고정점이 하나뿐인 K 에서는 "K 가 나타난다 ⇔ 그런 W 가 있다"(노트의 명제); 그래서 P* 가 D = 1 이고 고정점이 있는 경우의 "나타난다"와 같다.)
# A 는 PG(m-1,2) 의 점 부분집합 T 의 GL(m,2) 안정화군 Stab(T) 로 잡는다(이런 A 는 닫힌다: 안정화군의 궤도를 모두 제자리에 두는 원소는 T 와 보수를 제자리에 둔다).
#   T 는 크기 0..SMAXT(기본 15; 크기 s 와 31-s 는 같은 군을 준다) 의 모든 GL(m,2)-동치류를 궤도 확장으로 만든다.
# 각 A (|A| <= ASIZE, 0 이 아닌 고정 벡터가 없는 것만) 에서 A 의 부분군 켤레류 K 마다: 0 이 아닌 고정 벡터 없음, 닫힘, N_A(K) = K 를 거르고 W 를 찾는다(먼저 무작위 80개, 그다음 전수; 궤도 수가 RMAX 를 넘으면 무작위 표본만 보고 "표본만" 으로 적는다).
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 3g -c 'MM := 5; ASIZE := 3000; Read("scripts/check_pstar_setstab.g");' < /dev/null
# 줄 형식: "PSTAR M=.. T크기=.. T번호=.. |A|=.. |K|=.. 궤도수=.. 궤도 [..] W존재=true|false|표본만 ..", W 가 없으면 "PSTAR_FAIL ..." 을 더 적는다(반례 후보).
# ALOW 가 있으면 |A| > ALOW 인 A 만, TLIST 가 있으면 그 T번호(출력의 T번호)만 돌린다.
# 한계: 닫힌 A 중 점 집합 하나의 안정화군인 것만 본다(여러 색의 A_mu 는 그 부분군으로 나온다). |A| > ASIZE 인 A 는 건너뛴다.
SizeScreen([100000, 24]);
SetInfoLevel(InfoWarning, 0);
SetInfoLevel(InfoPerformance, 0);
LoadPackage("smallgrp");
Read("scripts/type_driven_absent.g");
if not IsBound(MM) then MM := 5; fi;
if not IsBound(ASIZE) then ASIZE := 3000; fi;
if not IsBound(SMAXT) then SMAXT := 15; fi;
if not IsBound(RMAX) then RMAX := 16; fi;
if not IsBound(SMINT) then SMINT := 0; fi;
GG := GroupsOfM(MM);
PP := GG.P;
nn2 := 2^MM;
Om := [2..nn2];
# 벡터 정수의 합(비트별 XOR)
XorInt := function(a, b)
  local r, q;
  r := 0; q := 1;
  while a > 0 or b > 0 do
    if (a mod 2) <> (b mod 2) then r := r + q; fi;
    a := QuoInt(a, 2); b := QuoInt(b, 2); q := q * 2;
  od;
  return r;
end;
# T 안의 공선 삼중쌍 수(점 번호 = 벡터 정수 + 1): 동치 판정 전의 불변량
NrColl := function(T)
  local c, i, j, z;
  c := 0;
  for i in [1..Length(T)] do
    for j in [i+1..Length(T)] do
      z := XorInt(T[i]-1, T[j]-1) + 1;
      if z > T[j] and z in T then c := c + 1; fi;
    od;
  od;
  return c;
end;
SetClasses := function(maxs)
  local res, cur, s, buckets, tp, T, St, o, x, T2, St2, inv, pos;
  res := [[[], PP]];
  cur := [[[], PP]];
  for s in [1..maxs] do
    buckets := [];
    for tp in cur do
      T := tp[1]; St := tp[2];
      for o in Orbits(St, Difference(Om, T)) do
        x := o[1];
        T2 := Set(Concatenation(T, [x]));
        St2 := Stabilizer(PP, T2, OnSets);
        inv := [Size(St2), SortedList(List(Orbits(St2, Om), Length)), NrColl(T2)];
        pos := PositionProperty(buckets, b -> b[1] = inv);
        if pos = fail then
          Add(buckets, [inv, [[T2, St2]]]);
        elif not ForAny(buckets[pos][2], t -> RepresentativeAction(PP, t[1], T2, OnSets) <> fail) then
          Add(buckets[pos][2], [T2, St2]);
        fi;
      od;
    od;
    cur := Concatenation(List(buckets, b -> b[2]));
    Append(res, cur);
    Print("# T 크기 ", s, ": 류 ", Length(cur), "개\n");
  od;
  return res;
end;
# W 의 존재 판정: K-궤도의 합집합 W 로 Stab_A(W) = K 인 것. 반환: true / false / "표본만"
FindW := function(A, K, orbsK)
  local kp, szK, mask, i, W, total, tries;
  kp := Length(orbsK);
  szK := Size(K);
  total := 2^kp;
  for tries in [1..Minimum(80, total)] do
    mask := Random(0, total - 1);
    W := [];
    for i in [1..kp] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbsK[i]); fi; od;
    if Size(Stabilizer(A, Set(W), OnSets)) = szK then return true; fi;
  od;
  if kp > RMAX then return "표본만"; fi;
  for mask in [0..total - 1] do
    W := [];
    for i in [1..kp] do if (QuoInt(mask, 2^(i-1)) mod 2) = 1 then Append(W, orbsK[i]); fi; od;
    if Size(Stabilizer(A, Set(W), OnSets)) = szK then return true; fi;
  od;
  return false;
end;
Reset(GlobalMersenneTwister, 1);
t0 := Runtime();
classes := SetClasses(SMAXT);
Print("# M=", MM, " 점 집합의 GL 동치류(크기 0..", SMAXT, ") ", Length(classes), "개 (", Int((Runtime() - t0) / 1000), "초)\n");
nA := 0; nK := 0; nFail := 0; nSample := 0;
for idx in [1..Length(classes)] do
  T := classes[idx][1];
  A := classes[idx][2];
  if Size(T) < SMINT then continue; fi;
  if IsBound(ALOW) and Size(A) <= ALOW then continue; fi;
  if IsBound(TLIST) and not idx in TLIST then continue; fi;
  if Size(A) > ASIZE then Print("# SKIP T크기=", Length(T), " T번호=", idx, " |A|=", Size(A), "\n"); continue; fi;
  if Size(A) = 1 then continue; fi;
  if ForAny(Orbits(A, Om), o -> Length(o) = 1) then continue; fi;   # A 가 0 이 아닌 고정 벡터를 가지면 모든 K 가 가진다
  ts := Runtime();
  nA := nA + 1;
  cc := ConjugacyClassesSubgroups(A);
  cnt := 0;
  for c in cc do
    K := Representative(c);
    if Size(K) = Size(A) or Size(K) = 1 then continue; fi;
    orbsK := List(Orbits(K, Om), Set);
    if ForAny(orbsK, o -> Length(o) = 1) then continue; fi;
    if Size(Normalizer(A, K)) <> Size(K) then continue; fi;
    S := A;
    for o in orbsK do S := Stabilizer(S, o, OnSets); od;
    if Size(S) <> Size(K) then continue; fi;
    res := FindW(A, K, orbsK);
    cnt := cnt + 1; nK := nK + 1;
    if res = "표본만" then nSample := nSample + 1; fi;
    Print("PSTAR M=", MM, " T크기=", Length(T), " T번호=", idx, " |A|=", Size(A), " |K|=", Size(K), " 궤도수=", Length(orbsK),
          " 궤도 ", List(orbsK, Length), " W존재=", res, "\n");
    if res = false then
      nFail := nFail + 1;
      Print("PSTAR_FAIL M=", MM, " T=", T, " |A|=", Size(A), " |K|=", Size(K), " 궤도 ", List(orbsK, Length), "\n");
    fi;
  od;
  Print("# T크기=", Length(T), " T번호=", idx, " |A|=", Size(A), " 궤도 ", List(Orbits(A, Om), Length), " A의 부분군 류 ", Length(cc), " 시험한 K ", cnt, "개 (", Int((Runtime() - ts) / 1000), "초)\n");
od;
Print("# 합계 M=", MM, ": 시험한 A ", nA, "개, 시험한 K ", nK, "개, W 없음 ", nFail, "개, 표본만 ", nSample, "개 (", Int((Runtime() - t0) / 1000), "초)\n");
QUIT;
