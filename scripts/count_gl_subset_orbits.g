# scripts/count_gl_subset_orbits.g (Claude가 쓴 코드이고 저자 검토 전이다)
# GL(m,2) 가 0 이 아닌 벡터 2^m - 1 개의 모든 부분집합 위에서 갖는 궤도 수를 번사이드 공식으로 센다(켤레류마다 크기 x 2^(순환 수)의 평균).
# 점의 수가 홀수라 어떤 부분집합도 자기 여집합과 같지 않으므로 여집합이 궤도를 둘씩 짝짓고, 크기가 (2^m - 2)/2 이하인 부분집합의 궤도 수는 전체의 절반이다.
# scripts/check_pstar_general.g 가 만드는 "점 집합의 GL 동치류(크기 0..SMAXT)"의 개수와 견주는 데 쓴다(노트 3절 "일반 n (7)" (파)의 (14): m = 5 에서 686개).
# 쓰는 법(저장소 맨 위 폴더): gap -q -c 'MM := 5; Read("scripts/count_gl_subset_orbits.g");' < /dev/null
SizeScreen([100000, 24]);
if not IsBound(MM) then MM := 5; fi;
CountGLSubsetOrbits := function(m)
  local G, vs, P, tot, c, g, cyc;
  G := GL(m, 2);
  vs := Filtered(Elements(GF(2)^m), v -> not IsZero(v));
  P := Group(List(GeneratorsOfGroup(G), g -> PermList(List(vs, v -> Position(vs, v*g)))));
  tot := 0;
  for c in ConjugacyClasses(P) do
    g := Representative(c);
    cyc := Length(Cycles(g, [1..Length(vs)]));
    tot := tot + Size(c) * 2^cyc;
  od;
  return tot / Size(P);
end;
Print("m = ", MM, ": GL(", MM, ",2)의 궤도 수(", 2^MM - 1, "점의 모든 부분집합) = ", CountGLSubsetOrbits(MM), ", 크기 0..", (2^MM - 2)/2, "인 것은 ", CountGLSubsetOrbits(MM)/2, "개\n");
if not IsBound(NOQUIT) then QUIT_GAP(0); fi;
