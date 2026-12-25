# export_cover_dump.g
# ===================
# `scripts/export_cover_data.g` 의 MergeData 는 K 의 오른쪽 잉여류를 하나씩 GAP 으로 훑는다. m = 4 에서 A = GL(4,2) 와 그 위수 1344 인 두 부분군(류 134, 135, 137)의
# 닫힌 K 는 잉여류가 322,560 개까지 되어 이 훑기가 K 하나에 수십 분에서 몇 시간 걸린다(GL(4,2) 의 K = 1 은 코셋 10만 개에 4분, 이후 갈수록 느려졌다).
# 같은 분할 계산을 numpy 로 하는 `scripts/merge_cover_data.py` 가 읽을 수 있게, 이 파일은 K 목록(ExportA 와 같은 방법)과 군의 생성원만 낸다.
#
# 사용: Read("작업폴더/scripts/type_driven_absent.g"); Read("작업폴더/scripts/export_cover_data.g"); Read("작업폴더/scripts/export_cover_dump.g");
#       DumpCoverM(4, [137], "all");     # K 전부.  "big": 닫혔고 |Gamma|/|K| > COVER_PAIR_ABOVE 인 K 만.
#       DUMP_CHECK_BELOW := 3000;        # 선택. |Gamma|/|K| 가 이 수 이하인 K 마다 같은 세션에서 GAP 의 MergeData 로 낸 줄(X 줄)도 적어 파이썬 쪽과 줄 전체를 견주게 한다(export_cover_data.g 가 건너뛰는 K, 곧 닫히지 않았고 |Gamma|/|K| > COVER_PAIR_ABOVE 인 K 는 뺀다).
#       (export_cover_data.g 를 읽지 않으면 X 줄은 적지 않는다.)
#       DUMP_DIRECT := true;             # 선택. 닫혔고 |Gamma|/|K| > COVER_PAIR_ABOVE 인 K(구판에서 분할 없이 내보냈던 것)마다 분할을 쓰지 않고 필요한 값의 수 c 를 정의 그대로 구한다(Y 줄). 닫힌 K 전부에 하려면 먼저 COVER_PAIR_ABOVE := 0; 을 주고 "big" 으로 부른다(저장된 점검은 그렇게 했다: notes/check_c_direct_output.txt).
#
# 출력(공백으로 나눔; 목록은 GAP 의 "[ 1, 2, 3 ]" 꼴):
#   # DUMP m=4 ci=137 |A|=20160 sizes=[ 15 ] n2=16 |Gamma|=322560 nK=342
#   # GAMMAGENS [ [ 2, 1, 3, ... ], ... ]            Gamma = V x| A 의 생성원(점 1..n2 의 상 목록)
#   D ci kk |K| k [K 의 점 위 궤도 크기] 닫힘 orb=[점 i 가 든 K-궤도 번호(궤도는 가장 작은 점 순)] gens=[[...], ...]   K 의 생성원
#   X ci kk |K| k [크기] 닫힘 이산수 분할수 [분할 1] ...    같은 K 에 대한 GAP MergeData 의 결과(export_cover_data.g 의 C 줄과 같은 꼴; DUMP_CHECK_BELOW 이하일 때만)
#   Y ci kk |K| k [크기] c 하한전수 훑은색칠수 chi=[...] t(ms)=..   DUMP_DIRECT 일 때. K-궤도 위 색칠 chi(색은 0..c-1)마다 점 위의 함수 g 의 Gamma-안정화군이 K 인지 군론으로 직접 본다.
#       c = 그런 색칠이 있는 가장 작은 색의 수(찾은 chi 를 줄에 적는다). c = 2 면 나타나고 c >= 3 이면 안 나타난다. 하한전수 = 1 이면 c-1 색 이하의 색칠을 모두
#       (제한 성장 문자열 = 색 이름 바꿈을 뺀 색칠) 훑어 없음을 확인한 것이고, 0 이면 일부는 무작위로 훑은 것이라 하한은 확인하지 못했다. 분할을 전혀 쓰지 않으므로 MergeData 와 SAT 와 독립이다.
# ci, kk 는 `export_cover_data.g` 의 것과 같은 규칙(같은 세션이면 같다)이지만 표시용이고, 파이썬은 (|K|, k, 궤도 크기, 모양)으로 알아본다.
#
# 2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다.

SizeScreen([100000, 24]);

# 색칠 chi (K-궤도 번호 -> 0..ncol-1)가 정하는 점 위의 함수의 Gamma-안정화군: 색깔류(점들의 집합)의 집합 안정화군을 차례로 교차한다(마지막 류는 나머지가 정한다).
# 위수가 |K| 에 닿으면(K 는 늘 들어 있다) 더 줄 수 없으므로 거기서 멈춘다.
ColoringStab := function(Gamma, orbsK, chi, ncol, ordK)
  local S, col, cls;
  S := Gamma;
  for col in [0..ncol-2] do
    cls := Union(orbsK{Filtered([1..Length(orbsK)], i -> chi[i] = col)});
    if Length(cls) > 0 then S := Stabilizer(S, cls, OnSets); fi;
    if Size(S) = ordK then return S; fi;
  od;
  return S;
end;

# K-궤도 k 개를 c 색 이하로 칠하는 제한 성장 문자열을 모두 훑어 안정화군이 K 인 색칠을 찾는다(찾으면 그 색칠, 없으면 fail).
DirectRGS := function(Gamma, orbsK, ordK, c)
  local k, chi, found, nvis, walk;
  k := Length(orbsK);
  chi := [];
  found := fail;
  nvis := 0;
  walk := function(i, used)
    local col, S;
    if i > k then
      nvis := nvis + 1;
      S := ColoringStab(Gamma, orbsK, chi, used, ordK);
      if Size(S) = ordK then found := ShallowCopy(chi); fi;
      return;
    fi;
    for col in [0..Minimum(used, c - 1)] do
      chi[i] := col;
      walk(i + 1, Maximum(used, col + 1));
      if found <> fail then return; fi;
    od;
    Unbind(chi[i]);
  end;
  walk(1, 0);
  return rec(found := found, visited := nvis);
end;

# 무작위 c-색칠 tries 개(고정된 난수원)를 훑어 찾는다.
DirectRandom := function(Gamma, orbsK, ordK, c, tries, rs)
  local k, t, chi, S;
  k := Length(orbsK);
  for t in [1..tries] do
    chi := List([1..k], i -> Random(rs, [0..c-1]));
    S := ColoringStab(Gamma, orbsK, chi, c, ordK);
    if Size(S) = ordK then return rec(found := chi, visited := t); fi;
  od;
  return rec(found := fail, visited := tries);
end;

# 필요한 값의 수 c: c = 2, 3, ... 마다 제한 성장 문자열의 수가 DIRECT_RGS_LIMIT(기본 60000) 이하이면 전수로, 아니면 무작위로 찾는다.
DirectC := function(Gamma, orbsK, ordK, cmax)
  local k, c, cnt, res, lowerExh, rs, vis;
  k := Length(orbsK);
  if not IsBound(DIRECT_RGS_LIMIT) then DIRECT_RGS_LIMIT := 60000; fi;
  rs := RandomSource(IsMersenneTwister, 20261225);
  lowerExh := true;
  vis := 0;
  for c in [2..Minimum(k, cmax)] do
    cnt := Sum([1..c], j -> Stirling2(k, j));
    if cnt <= DIRECT_RGS_LIMIT then
      res := DirectRGS(Gamma, orbsK, ordK, c);
    else
      res := DirectRandom(Gamma, orbsK, ordK, c, 3000, rs);
    fi;
    vis := vis + res.visited;
    if res.found <> fail then
      return rec(c := c, lowerExh := lowerExh, visited := vis, chi := res.found);
    fi;
    if cnt > DIRECT_RGS_LIMIT then lowerExh := false; fi;
  od;
  return rec(c := fail, lowerExh := lowerExh, visited := vis, chi := fail);
end;

DumpCoverA := function(m, P, V, A, ci, which)
  local n2, orbsA, S, O, Gamma, ccA, cj, Kb, W, comps, Nrm, cls, Ks, kk, K, orbsK, isClosed, sizes, orbOf, i, x, t0, nDump, md, p, dc, t1;
  n2 := 2^m;
  orbsA := List(Orbits(A, [2..n2]), Set);
  S := P;
  for O in orbsA do S := Stabilizer(S, O, OnSets); od;
  if Size(S) <> Size(A) then return fail; fi;
  t0 := Runtime();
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
  Print("# DUMP m=", m, " ci=", ci, " |A|=", Size(A), " sizes=", SortedList(List(orbsA, Length)), " n2=", n2, " |Gamma|=", Size(Gamma), " nK=", Length(Ks), "\n");
  Print("# GAMMAGENS ", List(GeneratorsOfGroup(Gamma), g -> ListPerm(g, n2)), "\n");
  nDump := 0;
  for kk in [1..Length(Ks)] do
    K := Ks[kk];
    orbsK := OrbSets(K, n2);
    isClosed := ClosedInGroup(Gamma, K, orbsK);
    if which = "big" and not (isClosed and Size(Gamma) / Size(K) > COVER_PAIR_ABOVE) then continue; fi;
    sizes := SortedList(List(orbsK, Length));
    orbOf := [];
    for i in [1..Length(orbsK)] do for x in orbsK[i] do orbOf[x] := i; od; od;
    Print("D ", ci, " ", kk, " ", Size(K), " ", Length(orbsK), " ", sizes, " ", Length(Filtered([isClosed], y -> y)), " orb=", orbOf,
          " gens=", List(GeneratorsOfGroup(K), g -> ListPerm(g, n2)), "\n");
    nDump := nDump + 1;
    if IsBound(DUMP_CHECK_BELOW) and IsBound(MergeData) and Size(Gamma) / Size(K) <= DUMP_CHECK_BELOW and (isClosed or Size(Gamma) / Size(K) <= COVER_PAIR_ABOVE) then
      md := MergeData(Gamma, K, orbsK, n2);
      Print("X ", ci, " ", kk, " ", Size(K), " ", Length(orbsK), " ", sizes, " ", Length(Filtered([isClosed], y -> y)), " ", md.nDiscrete, " ", Length(md.minimal));
      for p in md.minimal do Print(" ", p); od;
      Print("\n");
    fi;
    if IsBound(DUMP_DIRECT) and DUMP_DIRECT = true and isClosed and Size(Gamma) / Size(K) > COVER_PAIR_ABOVE then
      t1 := Runtime();
      dc := DirectC(Gamma, orbsK, Size(K), 7);
      Print("Y ", ci, " ", kk, " ", Size(K), " ", Length(orbsK), " ", sizes, " ", dc.c, " ", Length(Filtered([dc.lowerExh], y -> y)), " ", dc.visited,
            " chi=", dc.chi, " t(ms)=", Runtime() - t1, "\n");
    fi;
  od;
  Print("# t(ms)=", Runtime() - t0, " dumped=", nDump, "\n");
  return nDump;
end;

DumpCoverM := function(m, cisArg, which)
  local cis, G, P, V, AGLg, ccP, ci, A;
  G := GroupsOfM(m);
  P := G.P; V := G.V;
  AGLg := ClosureGroup(V, P);
  Reset(GlobalMersenneTwister, 1);
  ccP := ConjugacyClassesSubgroups(P);
  if cisArg = "all" then cis := [1..Length(ccP)]; else cis := cisArg; fi;
  Print("# m=", m, " |GL|=", Size(P), " classes=", Length(ccP), "\n");
  for ci in cis do
    A := Representative(ccP[ci]);
    DumpCoverA(m, P, V, A, ci, which);
  od;
end;
