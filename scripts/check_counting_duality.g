# scripts/check_counting_duality.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16)의 명제 DU(세기 쌍대성)의 점검: G = GL(b,2)의 부분군 H마다, 점의 s색칠 가운데 G 안 안정자군이 정확히 H인 것의 수와
#   초평면의 s색칠 가운데 안정자군이 정확히 H인 것의 수가 같다(점 위 작용과 초평면 위 작용의 치환 지표가 같으므로 모든 부분군 K에서 K-궤도 수가 같고, 뫼비우스 반전).
#   이 스크립트는 정의대로 s^n개의 색칠을 모두 훑어 안정자군(색 부류를 하나씩 제자리에 두는 G의 원소들)을 세어 두 쪽의 도수분포를 견준다.
#   점 위 작용은 v -> v g(행벡터), 초평면 위 작용은 초평면 ker(phi)를 phi -> phi (g^-1)^T로 쓴 것이다(phi는 0 아닌 행벡터이고 GF(2)에서는 초평면과 일대일이다).
# 입력(옵션): LINB(기본 3), SMAX(기본 4; 2부터 SMAX색칠까지), EXACT(true이면 안정자군을 원소 번호의 집합으로 구분하고, false이면 서명 [위수, 점 궤도 길이, 초평면 궤도 길이]로 구분한다; LINB = 3이면 true, 아니면 false가 기본).
# 출력: 색 수 s마다 "DU b=.. s=.. 색칠수=.. 점쪽 구분수=.. 초평면쪽 구분수=.. 분포 같음=true/false", 끝에 "DU 요약".
#   EXACT = true일 때 같음은 모든 부분군 H에서 정확한 도수가 같다는 뜻이고, false일 때는 서명별 도수가 같다는 뜻(필요조건)이다.
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "LINB := 3; SMAX := 4;" scripts/check_counting_duality.g < /dev/null (b = 3, s <= 4는 몇 초)
#   gap -q -o 4g -c "LINB := 4; SMAX := 2;" scripts/check_counting_duality.g < /dev/null (b = 4, s = 2는 1분 안쪽; s = 3은 3^15개라 하지 않는다)
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(LINB) then LINB := 3; fi;
if not IsBound(SMAX) then SMAX := 4; fi;
if not IsBound(EXACT) then EXACT := (LINB = 3); fi;
F := GF(2);
vecs := NormedRowVectors(F^LINB);
n := Length(vecs);
G0 := GL(LINB, 2);
OnPts := function(v, g) return v * g; end;
OnDual := function(phi, g) return phi * TransposedMat(g^-1); end;
gens0 := GeneratorsOfGroup(G0);
P := Group(List(gens0, g -> Permutation(g, vecs, OnPts)));
Q := Group(List(gens0, g -> Permutation(g, vecs, OnDual)));
iso := GroupHomomorphismByImages(P, Q, GeneratorsOfGroup(P), GeneratorsOfGroup(Q));
if iso = fail or not IsInjective(iso) then Error("두 작용이 같은 군의 충실한 작용이 아니다"); fi;
if EXACT then
  elmsP := AsSortedList(Elements(P));
  KeyOf := function(S) return Set(List(AsList(S), x -> PositionSorted(elmsP, x))); end;
else
  KeyOf := function(S)
    return [Size(S), SortedList(List(Orbits(S, [1 .. n]), Length)), SortedList(List(Orbits(Image(iso, S), [1 .. n]), Length))];
  end;
fi;
Stab := function(GP, f, s)
  local st, j, C;
  st := GP;
  for j in [1 .. s - 1] do
    C := Filtered([1 .. n], i -> f[i] = j);
    if Length(C) > 0 and Size(st) > 1 then st := Stabilizer(st, C, OnSets); fi;
  od;
  return st;
end;
allok := true;
for s in [2 .. SMAX] do
  tp := []; keysP := []; cntP := [];
  th := []; keysH := []; cntH := [];
  tot := s^n;
  for tr in [0 .. tot - 1] do
    f := List([1 .. n], i -> (QuoInt(tr, s^(i - 1)) mod s) + 1);
    kp := KeyOf(Stab(P, f, s));
    pos := PositionSorted(keysP, kp);
    if pos > Length(keysP) or keysP[pos] <> kp then
      Add(keysP, kp, pos); Add(cntP, 1, pos);
    else cntP[pos] := cntP[pos] + 1; fi;
    sh := Stab(Q, f, s);
    kh := KeyOf(PreImage(iso, sh));
    pos := PositionSorted(keysH, kh);
    if pos > Length(keysH) or keysH[pos] <> kh then
      Add(keysH, kh, pos); Add(cntH, 1, pos);
    else cntH[pos] := cntH[pos] + 1; fi;
  od;
  same := (keysP = keysH and cntP = cntH);
  if not same then allok := false; fi;
  Print("DU b=", LINB, " s=", s, " 색칠수=", tot, " 점쪽 구분수=", Length(keysP), " 초평면쪽 구분수=", Length(keysH), " 분포 같음=", same, "\n");
od;
Print("DU 요약 b=", LINB, " s=2..", SMAX, " 구분 방식=", EXACT, " 모두 같음=", allok, "\n");
