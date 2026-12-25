# check_extraspecial_lagrangian_actions.g
# 노트 3절 "일반 n (5)" 의 정리 G 의 증명이 쓰는 보조정리 L 을 e = 3, 4 에서 직접 확인한다.
#
# 보조정리 L.  G = 2^(1+2(e-1))_+ (플러스형 극단특수 2-군, 위수 2^(2e-1)), Z = 중심(위수 2) 일 때
#   위수 2^(e-1) 이고 Z 와 만나지 않는 부분군 B 는 모두 Aut(G) 로 서로 옮겨진다.
#   따라서 G 가 B 의 잉여류 2^e 개 위에 하는 작용(충실하고 이행적이며 중심이 고정점 없이 움직인다)은 순열군으로 하나뿐이다.
# 노트는 이 보조정리를 모든 e 에서 손으로 증명한다(자기동형이 G/Z 의 등거리변환을 모두 낳는다 -> 쌍곡 기저 -> 안쪽 자기동형이 Z 로의 단면을 모두 옮긴다).
# 이 파일은 e = 3, 4 에서
#   (0) 증명이 내는 수와 센 수가 같은가: |Aut(G)| = 2^(2(e-1)) |O^+_(2(e-1))(2)|, 그런 B 의 수 = 2^(e-1) prod_{i<e-1} (2^i + 1),
#       G-켤레류의 수 = prod_{i<e-1} (2^i + 1),
#   (1) 그런 B 가 Aut(G)-궤도 하나뿐인가,
#   (2) 그 작용이 부분집합 위에서 안정화군이 자명한 원소를 가지는가(곧 정칙 궤도가 있는가)
# 를 센다. (2) 는 증명에 없는 계산 부분이다.
# 쓰임: 정리 G 는 e >= 3 이면 K 가 나타남을 보이는데, e >= 5 는 합집합 한계로, e = 3, 4 는 보조정리 L 과 이 확인의 (2) 로 닫는다.
#
# 실행 (저장소 맨 위 폴더에서):
#   gap -A -q -o 3g scripts/check_extraspecial_lagrangian_actions.g < /dev/null
# 2026-11-27 처음 씀(GAP 4.16.1), 2026-12-25 에 (0) 을 더해 GAP 4.12.1 로 다시 돌렸다. Claude 가 쓴 코드이고 저자 검토 전이다.

SizeScreen([250, 25]);

CheckLemmaL := function(e)
    local G, Z, cl, all, A, orbs, o, B, T, hom, P, S, tries, found, k, subs, cnt, t0, np, nB, nCl;
    t0 := Runtime();
    G := ExtraspecialGroup(2^(2*e-1), "+");
    Z := Centre(G);
    Assert(0, Size(Z) = 2);
    cl := Filtered(ConjugacyClassesSubgroups(G),
                   c -> Size(Representative(c)) = 2^(e-1) and IsTrivial(Intersection(Representative(c), Z)));
    all := Concatenation(List(cl, c -> AsList(c)));
    A := AutomorphismGroup(G);
    orbs := Orbits(A, all, function(B, a) return Image(a, B); end);
    Print("e = ", e, ": |G| = ", Size(G), ", 위수 ", 2^(e-1), " 이고 Z 와 만나지 않는 부분군 ", Length(all),
          "개(G-켤레류 ", Length(cl), "개), Aut(G)-궤도 ", Length(orbs), "개\n");
    np := e - 1;                                   # n' = e - 1
    nCl := Product([0..np-1], i -> 2^i + 1);       # 극대 완전 특이 부분공간의 수 = G-켤레류의 수
    nB := 2^np * nCl;                              # 각 부분공간마다 Z 의 여군 2^np 개
    Print("   |Aut(G)| = ", Size(A), ", 2^(2n')|O^+_(2n')(2)| = ", 2^(2*np) * Size(GO(1, 2*np, 2)),
          ", 같은가: ", Size(A) = 2^(2*np) * Size(GO(1, 2*np, 2)), "\n");
    Print("   B 의 수 ", Length(all), " = 2^n' prod(2^i+1) = ", nB, ": ", Length(all) = nB,
          ";  G-켤레류 ", Length(cl), " = prod(2^i+1) = ", nCl, ": ", Length(cl) = nCl, "\n");
    Assert(0, Size(A) = 2^(2*np) * Size(GO(1, 2*np, 2)));
    Assert(0, Length(all) = nB and Length(cl) = nCl);
    for o in orbs do
        B := o[1];
        T := RightTransversal(G, B);
        hom := ActionHomomorphism(G, T, OnRight);
        P := Image(hom);
        Assert(0, Size(Kernel(hom)) = 1);              # 충실
        Assert(0, IsTransitive(P, [1..Length(T)]));    # 이행적
        Assert(0, ForAll(GeneratorsOfGroup(Z), z -> NrMovedPoints(Image(hom, z)) = Length(T)));  # 중심은 고정점이 없다
        # 정칙 부분집합(안정화군이 자명한 부분집합)을 찾는다. e = 3 은 전수, e = 4 는 무작위 시도.
        found := false;
        if Length(T) <= 8 then
            for S in Combinations([1..Length(T)]) do
                if Size(Stabilizer(P, S, OnSets)) = 1 then found := true; break; fi;
            od;
        else
            tries := 0;
            while not found and tries < 2000 do
                tries := tries + 1;
                S := Filtered([1..Length(T)], i -> Random([0,1]) = 1);
                if Size(Stabilizer(P, S, OnSets)) = 1 then found := true; fi;
            od;
        fi;
        Print("   궤도 대표 B 의 작용: 차수 ", Length(T), ", |P| = ", Size(P), ", 안정화군이 자명한 부분집합이 있는가: ", found, "\n");
    od;
    Print("   [", Runtime() - t0, " ms]\n");
end;

CheckLemmaL(3);
CheckLemmaL(4);
QUIT;
