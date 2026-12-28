# scripts/check_linear_xlevel_direct.g (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_linear_xlevel.py가 찾은 색칠 증명서를 G = GL(UD*WD, 2) 안에서 직접 검산한다.
# 파이썬이 --dump로 쓴 목록 COLS(항목: [류 번호, 색 수, 궤도별 색(1부터), 종류, 궤도(내보내기의 부분공간 색인 목록들)])를 읽고,
# 류마다 (가) Y를 "궤도를 하나씩 제자리에 두는 GL(UD,2)의 원소 전체"(닫힘)로 구성하고, (나) H = Y (x) GL(WD,2)를 크로네커 곱으로 만들고,
# (다) 점(V = F_2^UD (x) F_2^WD의 0 아닌 벡터)을 열공간의 궤도 색으로 칠하고, (라) H가 색 부류를 보존하는지와
# (마) G 안의 색칠 안정자 위수가 |H|인지를 센다(색칠이 H의 궤도에서 상수이므로 H <= 안정자이고, 위수가 같으면 증명서가 실제로 선다).
# 이 방법은 b = UD*WD가 작을 때만 쓸 수 있다(b = 8: 점 255개; b = 12는 GL(12,2) 안의 안정자 계산이 너무 느리다).
# 옵션: UD(= m), WD(= w), MCAP(= min(UD, WD), 기본), COLFILE(덤프 파일 이름), ONLY(비어 있지 않으면 이 번호의 류만).
#   (4, 2)처럼 오래 걸리는 설정은 ONLY로 류 번호를 나누어 두 프로세스로 돌린다(예: ONLY := [26 .. 81];). 류 25(|Y| = 8, k = 19) 하나가 40분이 넘어도 끝나지 않았고 나머지 77류는 코어 하나로 17분쯤 걸렸다.
#   그 류는 scripts/check_linear_xlevel_nauty.py(pynauty)가 몇 초에 확인한다.
# 사용법: gap -q -o 4g -c "UD := 4; WD := 2; COLFILE := \"cols_4_2.g\";" scripts/check_linear_xlevel_direct.g < /dev/null
SizeScreen([100000, 24]);
if not IsBound(UD) then UD := 4; fi;
if not IsBound(WD) then WD := 2; fi;
if not IsBound(MCAP) then MCAP := Minimum(UD, WD); fi;
if not IsBound(ONLY) then ONLY := []; fi;
Read(COLFILE);
F := GF(2);
vecs := Filtered(Elements(F^UD), v -> not IsZero(v));
G4 := GL(UD, 2);
hom1 := ActionHomomorphism(G4, vecs, OnRight);
P := Image(hom1);
subsOf := function(d)
  return List(Subspaces(F^UD, d), S -> Set(List(Filtered(Elements(S), v -> not IsZero(v)), v -> Position(vecs, v))));
end;
subs := Concatenation(List([1 .. MCAP], subsOf));
nsubs := Length(subs);
hom2 := ActionHomomorphism(P, subs, OnSets);
Psub := Image(hom2);
vecs8 := Filtered(Elements(F^(UD * WD)), v -> not IsZero(v));
G8 := GL(UD * WD, 2);
P8 := Action(G8, vecs8, OnRight);
# 텐서 t = sum t_ij e_i (x) f_j(성분 v[(i-1)*WD + j])의 열공간 = 행렬 R_ji = v[(i-1)*WD + j]의 행공간
colspaceIdx := function(v)
  local R, S, idx;
  R := List([1 .. WD], j -> List([1 .. UD], i -> v[(i - 1) * WD + j]));
  S := Subspace(F^UD, R);
  idx := Set(List(Filtered(Elements(S), x -> not IsZero(x)), x -> Position(vecs, x)));
  return Position(subs, idx);
end;
subOfPoint := List(vecs8, colspaceIdx);
# 류 하나를 검산한다(참이면 H가 색 부류를 보존하고 안정자 위수가 |H|와 같다)
checkOne := function(ent)
  local orbs, cl, o, Ymat, gens, H, hsize, orbOf, j, s, ncol, classes, okH, S, c;
  orbs := ent[5];
  cl := Psub;
  for o in orbs do cl := Stabilizer(cl, o, OnSets); od;
  Ymat := PreImage(hom1, PreImage(hom2, cl));
  gens := Concatenation(List(GeneratorsOfGroup(Ymat), y -> KroneckerProduct(y, IdentityMat(WD, F))),
                        List(GeneratorsOfGroup(GL(WD, 2)), g -> KroneckerProduct(IdentityMat(UD, F), g)));
  H := Group(gens);
  hsize := Size(Ymat) * Size(GL(WD, 2));
  orbOf := [];
  for j in [1 .. Length(orbs)] do for s in orbs[j] do orbOf[s] := j; od; od;
  ncol := ent[2];
  classes := List([1 .. ncol], c -> Filtered([1 .. Length(vecs8)], p -> ent[3][orbOf[subOfPoint[p]]] = c));
  okH := ForAll(GeneratorsOfGroup(H), h -> ForAll(classes, C -> Set(List(vecs8{C}, v -> Position(vecs8, v * h))) = Set(C)));
  S := P8;
  for c in [1 .. ncol - 1] do S := Stabilizer(S, classes[c], OnSets); od;
  Print("DIRECT 류 ", ent[1], " |Y|=", Size(Ymat), " 색 ", ncol, " (", ent[4], ") 색 부류 크기 ", List(classes, Length),
        " H 보존 ", okH, " |H|=", hsize, " |Stab_G|=", Size(S), " ", Size(S) = hsize, "\n");
  return okH and Size(S) = hsize;
end;
nok := 0; nbad := 0;
for ent in COLS do
  if ONLY <> [] and not ent[1] in ONLY then continue; fi;
  if checkOne(ent) then nok := nok + 1; else nbad := nbad + 1; fi;
od;
Print("DIRECT 끝: 안정자 위수가 |H|와 같은 색칠 ", nok, "개, 다른 색칠 ", nbad, "개\n");
