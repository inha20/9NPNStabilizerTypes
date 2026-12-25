# check_cover_isomorphism.g
# =========================
# scripts/analyze_lc_obstruction.py --cover-iso-out 파일.g 가 낸 COVERISO 를 읽는다. 유형마다 N 쪽 최소 국소 덮개 Delta 가 여럿일 때
# 덮개마다 N~ 의 "국소 장애물군" X_Delta (Delta 밖의 K-궤도를 모두 고정하는 N~ 의 원소들이 Delta 위에 하는 작용)의 생성원이 들어 있다.
# 덮개들의 X_Delta 가 Delta 위의 순열군으로 서로 켤레인지(Sym(d) 안에서; 점의 이름을 바꾸는 것까지 같은 군이다) 가리고,
# 켤레가 아닌 것이 있으면 군으로 동형인지(IsomorphismGroups; 위수가 2000 이하일 때, 아니면 위수와 궤도 길이만)를 가린다.
#
# 실행 (저장소 맨 위 폴더에서):
#   gap -q -o 4g -c 'Read("파일.g"); Read("scripts/check_cover_isomorphism.g"); CheckCoverIso(COVERISO); QUIT;' < /dev/null
# 출력: 유형마다 I 줄:  I m ci |A| kk 덮개수 d 켤레류수 동형류수  ( 켤레류수 = 1 이면 모든 최소 덮개의 군이 순열군으로 같다 )
#       끝에 요약. 어긋남(켤레류가 둘 이상)이 있으면 "I!" 줄로 따로 보인다.
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

SizeScreen([100000, 24]);

CheckCoverIso := function(L)
  local r, covers, groups, classes, c, g, found, cls, d, nconj, niso, tot, nmulti, nconj1, nbad, X, Y, orders, isoClasses, cl, ok;
  tot := 0; nconj1 := 0; nbad := 0;
  for r in L do
    covers := r[6];
    groups := [];
    for c in covers do
      d := c[1];
      if Length(c[3]) = 0 then g := Group(()); else g := Group(List(c[3], PermList)); fi;
      if Size(g) <> c[2] then Error("위수가 다르다: ", r[1], " ", r[2], " ", r[4]); fi;
      Add(groups, [d, g]);
    od;
    if Length(Set(List(groups, x -> x[1]))) <> 1 then Error("덮개마다 d 가 다르다"); fi;
    d := groups[1][1];
    classes := [];                       # 켤레류 대표(군)들
    for g in groups do
      found := false;
      for cls in classes do
        if Size(cls[1]) = Size(g[2]) and SortedList(List(Orbits(cls[1], [1..d]), Length)) = SortedList(List(Orbits(g[2], [1..d]), Length))
           and IsConjugate(SymmetricGroup(d), cls[1], g[2]) then
          cls[2] := cls[2] + 1; found := true; break;
        fi;
      od;
      if not found then Add(classes, [g[2], 1]); fi;
    od;
    nconj := Length(classes);
    # 켤레가 아닌 대표들이 군으로 동형인가
    isoClasses := [];
    for cl in classes do
      found := false;
      for X in isoClasses do
        if Size(X[1]) = Size(cl[1]) and (Size(cl[1]) > 2000 or IsomorphismGroups(X[1], cl[1]) <> fail) then
          if Size(cl[1]) > 2000 then Print("# 위수 ", Size(cl[1]), " > 2000: 동형 판정은 위수만 견줌\n"); fi;
          found := true; break;
        fi;
      od;
      if not found then Add(isoClasses, [cl[1]]); fi;
    od;
    niso := Length(isoClasses);
    tot := tot + 1;
    if nconj = 1 then nconj1 := nconj1 + 1; fi;
    if nconj > 1 then Print("I! "); else Print("I "); fi;
    Print(r[1], " ", r[2], " ", r[3], " ", r[4], " ", r[5], " ", d, " ", nconj, " ", niso, "\n");
    if niso > 1 then nbad := nbad + 1; fi;
  od;
  Print("# 최소 덮개가 둘 이상인 유형 ", tot, "개 가운데 모든 최소 덮개의 군이 순열군으로 켤레인 유형 ", nconj1, "개; 군으로도 동형이 아닌 덮개가 있는 유형 ", nbad, "개\n");
end;
