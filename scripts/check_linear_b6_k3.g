# scripts/check_linear_b6_k3.g (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16)의 계산 5(보충): GL(6,2)의 점에서 닫힌 군 표본(scripts/sample_linear_b6_closed.g)에서 위수가 336이고 점 궤도 크기가 [7, 14, 42]인 류가
#   정리 CE의 K_3 = GL(3,2) (x) C_2와 GL(6,2) 안에서 켤레인지를 가린다.
#   K_3은 F_2^6 = U + U(U = F_2^3)의 행벡터 (u1, u2)에 g in GL(3,2)가 (u1 g, u2 g)로 작용하는 군(블록 대각 행렬 diag(g, g))과 두 성분을 맞바꾸는 행렬로 생성한 군이다(위수 336).
# 입력(옵션): SAMPLEFILE(CLASSGENS를 담는 표본 파일). 선택 옵션 ORDERS(가릴 위수 목록; 기본 [336]).
# 출력: 위수가 맞는 류마다 한 줄 "K3 류=i |H|=.. 궤도=[..] K_3과 켤레=true/false"와 끝의 "K3 요약 ...".
# 쓰는 법(저장소 맨 위 폴더): gap -q -o 4g -c "SAMPLEFILE := \"b6_samples.g\";" scripts/check_linear_b6_k3.g < /dev/null
SizeScreen([1000, 24]);
SetInfoLevel(InfoWarning, 0);
if not IsBound(SAMPLEFILE) then Error("옵션 SAMPLEFILE이 필요하다"); fi;
if not IsBound(ORDERS) then ORDERS := [336]; fi;
F := GF(2);
vecs := NormedRowVectors(F^6);
npts := Length(vecs);
G := Group(List(GeneratorsOfGroup(GL(6, 2)), g -> Permutation(g, vecs, OnRight)));
Read(SAMPLEFILE);
blockdiag := function(g)
  local M, i, j;
  M := NullMat(6, 6, F);
  for i in [1 .. 3] do
    for j in [1 .. 3] do
      M[i][j] := g[i][j]; M[i + 3][j + 3] := g[i][j];
    od;
  od;
  return M;
end;
swapmat := NullMat(6, 6, F);
for i in [1 .. 3] do swapmat[i][i + 3] := One(F); swapmat[i + 3][i] := One(F); od;
K3 := Group(Concatenation(List(GeneratorsOfGroup(GL(3, 2)), g -> Permutation(blockdiag(g), vecs, OnRight)), [Permutation(swapmat, vecs, OnRight)]));
Print("K3 구성: |K_3|=", Size(K3), " 궤도=", SortedList(List(Orbits(K3, [1 .. npts]), Length)), "\n");
nfound := 0; nconj := 0;
for i in [1 .. Length(CLASSGENS)] do
  H := Group(Concatenation([()], List(CLASSGENS[i], l -> PermList(l))));
  if Size(H) in ORDERS then
    orbs := SortedList(List(Orbits(H, [1 .. npts]), Length));
    if orbs = SortedList(List(Orbits(K3, [1 .. npts]), Length)) then
      nfound := nfound + 1;
      cj := IsConjugate(G, H, K3);
      if cj then nconj := nconj + 1; fi;
      Print("K3 류=", i, " |H|=", Size(H), " 궤도=", orbs, " K_3과 켤레=", cj, "\n");
    fi;
  fi;
od;
Print("K3 요약 표본 류 ", Length(CLASSGENS), "개 가운데 위수와 궤도 크기가 K_3과 같은 류 ", nfound, "개, 그 가운데 K_3과 켤레인 류 ", nconj, "개\n");
