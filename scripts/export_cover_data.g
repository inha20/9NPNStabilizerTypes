# export_cover_data.g
# ===================
# `scripts/type_driven_absent.g` 의 안 나타남 판정(덮개 판정)을 다른 방법으로 다시 하기 위한 원자료를 낸다.
# `scripts/check_cover_sat.py` 가 이 출력을 읽어 SAT 풀이기로 안 나타남을 다시 판정하고, 같은 A 의 type_driven_absent.g 출력과 견준다.
#
# 배경(노트 3절 "일반 n (5)"의 정리 E). K <= Gamma = V x| A, K ∩ V = 1, K 의 점 위 궤도가 k 개라 하자.
#   K 가 닫혔다  <=>  K 밖의 Gamma 의 원소는 어떤 K-궤도 하나를 제자리에 두지 않는다 (K-궤도마다 다른 값을 준 색칠의 안정화군이 K).
#   K 가 나타난다 <=>  어떤 K-불변 2-색칠 g (K-궤도 위의 함수 {1..k} -> {0,1}) 도 K 밖의 Gamma 의 원소로 고정되지 않는다.
# Gamma 의 원소 gamma (K 밖)가 g 를 고정하면 g 는 "K-궤도 orb(x) 와 orb(gamma x) 를 이은" 연결성분 분할의 블록마다 상수이다.
# 그래서 gamma 마다 분할 P_gamma 를 만들고(오른쪽 잉여류의 대표원만 보면 된다) 가장 고운 분할만 남긴다(고운 분할의 상수 색칠이 거친 분할의 것을 품는다).
#   안 나타난다 <=> 모든 색칠이 남긴 분할 가운데 어떤 것의 블록마다 상수이다.
# type_driven_absent.g 의 CoverAbsent 는 이를 무작위 색칠과 전수 훑기로 가렸다. 여기서는 분할만 내고, 색칠 쪽은 SAT 가 가린다.
#
# 사용: Read("작업폴더/scripts/type_driven_absent.g"); Read("작업폴더/scripts/export_cover_data.g");
#       ExportM(3, "all");            # m = 3 의 닫힌 A 전부(번호는 RunM 과 같은 규칙)
#       ExportSub(5, E, 0);           # 부분군 A (GroupsOfM(5).P 의 부분군) 하나. 번호 0 은 표시용 이름이다 (E_5 를 이렇게 낸다)
#
# 출력 (한 줄 = 한 K, 공백으로 나눔; 분할은 GAP 의 목록 출력 "[ 1, 1, 3 ]" 그대로):
#   C ci kk |K| k [K 의 점 위 궤도 크기] 닫힘 이산수 분할수 [분할 1] [분할 2] ...
#   닫힘   : ClosedInGroup 의 결과 (1/0).
#   이산수 : Gamma 의 K-오른쪽 잉여류 가운데 K 가 아니면서 모든 K-궤도를 제자리에 두는 것의 수 (닫힘 <=> 0).
#   분할   : K-궤도 1..k 가운데 연결성분의 가장 작은 번호를 담은 길이 k 의 목록. 가장 고운 분할만.
#   K 가 닫히지 않았고 |Gamma|/|K| > COVER_PAIR_ABOVE 이면 분할을 만들지 않고 줄 끝에 skip 을 쓴다(닫히지 않은 K 의 분할은 안 나타남 판정에 쓰이지 않는다).
#   닫힌 K 는 잉여류가 아무리 많아도 분할을 만든다(m = 4 의 A = GL(4,2) 의 K = 1 은 잉여류가 322,560 개). 2026-12-25 이전 판은 닫힌 K 도 건너뛰어
#   m = 4 의 안 나타나는 유형 33개가 분할 없이 남았다(그 판의 notes/analyze_local_cover_output.txt 에 SKIPABS 줄로 모양만 있다).
#   다만 이 파일의 MergeData 는 K 의 잉여류를 GAP 인터프리터로 하나씩 훑어서 m = 4 의 류 134, 135, 137(|A| = 1344, 1344, 20160)의 닫힌 K 에서는 너무 느리다
#   (K = 1 은 잉여류가 2만~32만 개이고 15만 개까지 8분이 걸리며 갈수록 느려진다). notes/cover_export_m4.txt.gz 의 이 세 류는 scripts/export_cover_dump.g 가 낸 덤프를
#   scripts/merge_cover_data.py 로 합쳐 냈다. 두 방법이 같은 GAP 세션의 줄과 줄 전체가 같음은 notes/merge_cover_data_check_output.txt 에 있다.
# 번호 ci, kk 는 이 세션 안에서만 뜻이 있다. GAP 이 같은 위수의 류들을 나열하는 순서는 세션(읽은 파일, 스크립트 판본)에 따라 바뀔 수 있고
# (m = 3 에서 위수 4 인 두 류의 번호가 서로 바뀌는 것을 확인했다), kk 도 같다. check_cover_sat.py 는 그래서 A 를 (위수, 궤도 크기, K 의 수)로 알아본다.
#
# 2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.

SizeScreen([100000, 24]);     # Print 가 긴 목록을 줄바꿈하지 않게 한다 (한 줄 = 한 K)

# Gam 의 K 밖 오른쪽 잉여류의 대표원마다 K-궤도 위 연결성분 분할을 만들어 (이산수, 가장 고운 분할 목록) 을 낸다.
MergeData := function(Gam, K, orbsK, n2)
  local k, orbOf, i, x, parts, g, parent, r1, r2, roots, minimal, p, q, refines, ok, trans, nDiscrete, sorted;
  k := Length(orbsK);
  orbOf := [];
  for i in [1..k] do for x in orbsK[i] do orbOf[x] := i; od; od;
  parts := [];
  nDiscrete := 0;
  trans := RightTransversal(Gam, K);
  for g in trans do
    if g in K then continue; fi;
    parent := [1..k];
    for x in [1..n2] do
      r1 := orbOf[x]; while parent[r1] <> r1 do r1 := parent[r1]; od;
      r2 := orbOf[x^g]; while parent[r2] <> r2 do r2 := parent[r2]; od;
      if r1 < r2 then parent[r2] := r1; elif r2 < r1 then parent[r1] := r2; fi;
    od;
    roots := List([1..k], function(i) local r; r := i; while parent[r] <> r do r := parent[r]; od; return r; end);
    if ForAll([1..k], i -> roots[i] = i) then nDiscrete := nDiscrete + 1; else AddSet(parts, roots); fi;
  od;
  sorted := List(parts, q -> [Number([1..k], i -> q[i] <> i), q]);
  Sort(sorted);
  minimal := [];
  for q in List(sorted, x -> x[2]) do
    ok := true;
    for p in minimal do
      refines := true;
      for i in [1..k] do if q[p[i]] <> q[i] then refines := false; break; fi; od;
      if refines then ok := false; break; fi;
    od;
    if ok then Add(minimal, q); fi;
  od;
  return rec(nDiscrete := nDiscrete, minimal := minimal);
end;

# 한 A (GL(m,2) 의 부분군, 점 1..2^m 위의 순열군)의 K 나열은 ProcessA 와 같은 규칙으로 한다.
ExportA := function(m, P, V, A, ci)
  local n2, orbsA, S, O, Gamma, ccA, cj, Kb, W, comps, Nrm, cls, Ks, kk, K, orbsK, isClosed, md, p, sizes, t0;
  n2 := 2^m;
  orbsA := List(Orbits(A, [2..n2]), Set);
  S := P;
  for O in orbsA do S := Stabilizer(S, O, OnSets); od;
  if Size(S) <> Size(A) then return fail; fi;
  t0 := Runtime();
  Print("# EXPORT ci=", ci, " |A|=", Size(A), " sizes=", SortedList(List(orbsA, Length)), "\n");
  Gamma := ClosureGroup(V, A);
  if Size(Gamma) <> n2 * Size(A) then Error("Gamma order"); fi;
  ccA := ConjugacyClassesSubgroups(A);
  Ks := [];
  for cj in [1..Length(ccA)] do
    Kb := Representative(ccA[cj]);
    W := ClosureGroup(V, Kb);
    comps := ComplementClassesRepresentatives(W, V);
    if Length(comps) = 0 then continue; fi;
    Nrm := Normalizer(Gamma, W);
    cls := MergeByElements(n2, W, comps, GeneratorsOfGroup(Nrm));
    Append(Ks, List(Set(cls), j -> comps[j]));
  od;
  Print("# stage K-list done ci=", ci, " nK=", Length(Ks), " t=", Runtime() - t0, "\n");
  for kk in [1..Length(Ks)] do
    K := Ks[kk];
    orbsK := OrbSets(K, n2);
    isClosed := ClosedInGroup(Gamma, K, orbsK);
    sizes := SortedList(List(orbsK, Length));
    Print("C ", ci, " ", kk, " ", Size(K), " ", Length(orbsK), " ", sizes, " ", Length(Filtered([isClosed], x -> x)), " ");
    if not isClosed and Size(Gamma) / Size(K) > COVER_PAIR_ABOVE then
      Print("skip\n");
      continue;
    fi;
    md := MergeData(Gamma, K, orbsK, n2);
    Print(md.nDiscrete, " ", Length(md.minimal));
    for p in md.minimal do Print(" ", p); od;
    Print("\n");
  od;
  Print("# t(ms)=", Runtime() - t0, "\n");
  return Length(Ks);
end;

ExportM := function(m, cisArg)
  local cis, G, P, V, AGLg, ccP, ci, A;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  AGLg := ClosureGroup(V, P);            # RunM 과 같은 호출 순서로 하여 류 번호가 RunM 의 것과 같게 한다 (번호는 P 의 내부 상태에도 좌우된다)
  Reset(GlobalMersenneTwister, 1);
  ccP := ConjugacyClassesSubgroups(P);
  if cisArg = "all" then cis := [1..Length(ccP)]; else cis := cisArg; fi;
  Print("# m=", m, " |GL|=", Size(P), " classes=", Length(ccP), "\n");
  for ci in cis do
    A := Representative(ccP[ci]);
    ExportA(m, P, V, A, ci);
  od;
end;

ExportSub := function(m, A, ci)
  local G;
  G := GroupsOfM(m);
  if not IsSubgroup(G.P, A) then Error("A 가 GL(m,2) 의 부분군이 아님"); fi;
  return ExportA(m, G.P, G.V, A, ci);
end;
