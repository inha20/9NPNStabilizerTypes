# scripts/check_linear_b6_duality_c_gap.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16)의 계산 3의 독립 점검: scripts/check_linear_b6_duality_c.py(pynauty)가 낸 c(H), c(쌍대)를 GAP이 따로 센다.
#   GAP은 GL(6,2)를 점 63개 위의 순열군으로 놓고 H-궤도를 s개 부류로 묶는 분할(s = 2부터 아래의 상한까지)마다 부류를 하나씩 집합으로 고정하는 안정자군(OnSets, 분할 역추적)의 위수가 |H|인지 본다.
#   pynauty 쪽은 결합 그래프의 자기동형군 위수를 세므로 코드 경로가 다르다. c의 정의(안정자군이 H인 색칠 가운데 색 수의 최솟값)는 두 쪽이 같으므로 정의 자체의 잘못은 잡지 못한다.
#   센 색 수의 상한은 pynauty 쪽과 같다: 점 궤도 수 k가 9 이하이면 3, 10 이상이면 2. 결과 0은 상한 안에서 없다는 뜻이다.
# 입력(옵션, 모두 필수): SAMPLEFILE(scripts/sample_linear_b6_closed.g의 표본 파일), DUALFILE(scripts/export_linear_b6_duals.g의 출력), OUTPUTFILE(notes/check_linear_b6_duality_c_output.txt; "C6 류=" 줄을 읽는다).
#   같은 류의 줄이 여럿이면 두 쪽이 모두 결정된(None이 아닌) 마지막 줄을 쓴다.
# 선택 옵션: TLIM(군 하나당 초 단위 제한, 기본 120), STEP(c = 2인 류는 류 번호가 STEP의 배수인 것만 고른다, 기본 5; c가 2가 아닌 류는 모두 고른다), ONLY(류 번호의 목록; 주면 고르는 규칙을 통과한 류 가운데 그 번호들만 센다. 실행을 나누어 돌릴 때 쓴다).
#   고르는 규칙이 류 번호만 보므로 류가 더 결정되어 출력 파일에 줄이 늘어도 이미 점검한 류의 줄은 그대로이다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "SAMPLEFILE := \"b6_samples.g\"; DUALFILE := \"b6_duals.g\"; OUTPUTFILE := \"notes/check_linear_b6_duality_c_output.txt\";" scripts/check_linear_b6_duality_c_gap.g < /dev/null (기본값으로 류 223개를 한 번에 돌리면 코어 하나로 20분쯤)
# 출력 줄: "VAL 류=i |H|=.. k=.. pynauty c(H)=.. c(쌍대)=.. GAP c(H)=.. c(쌍대)=.. 일치=true/false", 시간 제한이면 GAP 쪽 값이 -1이고 "일치=시간제한"이다. 마지막에 "VAL 요약" 줄.
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(SAMPLEFILE) or not IsBound(DUALFILE) or not IsBound(OUTPUTFILE) then Error("옵션 SAMPLEFILE, DUALFILE, OUTPUTFILE이 필요하다"); fi;
if not IsBound(TLIM) then TLIM := 120; fi;
if not IsBound(STEP) then STEP := 5; fi;
if not IsBound(ONLY) then ONLY := fail; fi;
MD := 6;
F := GF(2);
vecs := NormedRowVectors(F^MD);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(MD, 2)), g -> Permutation(g, vecs, OnRight)));
Read(SAMPLEFILE); Read(DUALFILE);
if List(vecs, v -> List(v, IntFFE)) <> VECS then Error("점의 순서가 표본 파일과 다르다"); fi;
mk := function(gl) return Group(Concatenation([()], List(gl, l -> PermList(l))), ()); end;
# 줄에서 key 다음부터 다음 공백(또는 줄 끝)까지의 글자
Token := function(line, key)
  local p, q;
  p := PositionSublist(line, key);
  if p = fail then return fail; fi;
  p := p + Length(key);
  q := Position(line, ' ', p - 1);
  if q = fail then q := Length(line) + 1; fi;
  return line{[p .. q - 1]};
end;
# OUTPUTFILE의 "C6 류=" 줄을 읽는다
rows := [];
inp := InputTextFile(OUTPUTFILE);
while true do
  line := ReadLine(inp);
  if line = fail then break; fi;
  NormalizeWhitespace(line);
  if PositionSublist(line, "C6 류=") = 1 then
    a := Token(line, "c(H)="); b := Token(line, "c(쌍대)=");
    if a <> "None" and b <> "None" then
      rows[Int(Token(line, "류="))] := [Int(Token(line, "|H|=")), Int(Token(line, "k=")), Int(a), Int(b)];
    fi;
  fi;
od;
CloseStream(inp);
# 점검할 류: c가 2가 아닌 류는 모두, c = 2인 류는 류 번호가 STEP의 배수인 것
sel := [];
for i in [1 .. Length(rows)] do
  if IsBound(rows[i]) then
    if (rows[i][3] <> 2 or rows[i][4] <> 2 or i mod STEP = 0) and (ONLY = fail or i in ONLY) then Add(sel, i); fi;
  fi;
od;
# 궤도 k개를 s개 부류로 묶는 분할(제한 성장 문자열)을 훑어 안정자군의 위수가 |X|인 것을 찾는다. 있으면 s, 없으면 0, 시간 제한이면 -1.
CofGroup := function(X, maxc, tlim)
  local orbs, k, s, t0, found, timeout, walk, lab, ordX;
  orbs := List(Orbits(X, [1 .. npts]), Set);
  k := Length(orbs);
  ordX := Size(X);
  t0 := Runtime();
  timeout := false;
  walk := 0;
  for s in [2 .. maxc] do
    found := false;
    lab := ListWithIdenticalEntries(k, 0);
    walk := function(pos, mx)
      local l, blocks, st, b;
      if found or timeout then return; fi;
      if pos > k then
        if mx + 1 = s then
          blocks := List([0 .. s - 2], b -> Union(orbs{Filtered([1 .. k], j -> lab[j] = b)}));
          st := G;
          for b in blocks do
            if Size(st) > ordX then st := Stabilizer(st, b, OnSets); fi;
          od;
          if Size(st) = ordX then found := true; fi;
          if (Runtime() - t0) > 1000 * tlim then timeout := true; fi;
        fi;
        return;
      fi;
      for l in [0 .. Minimum(mx + 1, s - 1)] do
        lab[pos] := l;
        walk(pos + 1, Maximum(mx, l));
        if found or timeout then return; fi;
      od;
    end;
    walk(2, 0);
    if found then return s; fi;
    if timeout then return -1; fi;
  od;
  return 0;
end;
nok := 0; nbad := 0; nto := 0;
for i in sel do
  e := rows[i];
  k := e[2];
  maxc := 2; if k <= 9 then maxc := 3; fi;
  H := mk(CLASSGENS[i]); D := mk(DUALGENS[i]);
  if Size(H) <> e[1] or Size(D) <> e[1] then Error("위수가 다르다 류=", i); fi;
  cH := CofGroup(H, maxc, TLIM); cD := CofGroup(D, maxc, TLIM);
  if cH = -1 or cD = -1 then
    nto := nto + 1; ok := "시간제한";
  else
    ok := (cH = e[3] and cD = e[4]);
    if ok then nok := nok + 1; else nbad := nbad + 1; fi;
  fi;
  Print("VAL 류=", i, " |H|=", e[1], " k=", k, " pynauty c(H)=", e[3], " c(쌍대)=", e[4], " GAP c(H)=", cH, " c(쌍대)=", cD, " 일치=", ok, "\n");
od;
Print("VAL 요약 읽은 류 ", Number(rows, r -> true), "개 가운데 점검한 류 ", Length(sel), "개: 일치 ", nok, "개, 불일치 ", nbad, "개, 시간 제한 ", nto, "개 (STEP=", STEP, ", TLIM=", TLIM, ")\n");
QUIT_GAP(0);
