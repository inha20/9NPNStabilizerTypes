# check_subnormal_orbit.g
# =======================
# 노트 3절 "일반 n (7)"의 c <= D + 1 에 대한 한 충분조건을 시험한다.
#   (보조정리) K-궤도 o* 가 있어 K 가 Stab_P(o*) (o* 를 집합으로 고정하는 P 의 원소들의 군) 안에서 준정규이면 c <= D + 1 이다.
#   증명은 노트에 있다: N~ 의 구별 D-색칠 chi 에서 o* 만 새 색으로 바꾸면 안정화군은 Stab_P(o*) 의 부분군 J' 이고 N_J'(K) = K 이다. K 가 J' 의 준정규이면 J' = K.
# 이 스크립트는 안 나타나는 유형마다 모든 K-궤도 o 에서 K 가 Stab_P(o) 의 준정규(IsSubnormal), 정규(IsNormal)인지와 |Stab_P(o)|/|K| 를 낸다.
# 입력: scripts/dump_to_gap_data.py 가 만든 TYPEDATA.
#
# 실행 (저장소 맨 위 폴더에서):
#   python3 -I scripts/dump_to_gap_data.py --dump notes/dump_absent_types_output.txt.gz --parts notes/compare_c_distinguishing_parts.jsonl.gz --out /tmp/typedata.g
#   gap -q -o 4g -c 'Read("/tmp/typedata.g"); Read("scripts/check_subnormal_orbit.g"); CheckSubnormalOrbit(TYPEDATA); QUIT;' < /dev/null
# 출력: R i m |A| |K| k D c [ [궤도 크기, |Stab|/|K|, 준정규, 정규], ... ]   (유형 하나당 한 줄; 7초쯤)
# 2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.

SizeScreen([100000, 24]);

CheckSubnormalOrbit := function(L)
  local r, n2, Gam, K, orbs, res, o, S;
  for r in L do
    n2 := 2^r.m;
    Gam := Group(List(r.gg, PermList), ());
    K := Group(List(r.kg, PermList), ());
    if Size(Gam) <> n2 * r.A or Size(K) <> r.Ksz then Error("위수가 다르다: ", r.i); fi;
    orbs := List(Orbits(K, [1..n2]), Set);
    if Length(orbs) <> r.k then Error("궤도 수가 다르다: ", r.i); fi;
    res := [];
    for o in orbs do
      S := Stabilizer(Gam, o, OnSets);
      Add(res, [Length(o), Size(S) / r.Ksz, IsSubnormal(S, K), IsNormal(S, K)]);
    od;
    Print("R ", r.i, " ", r.m, " ", r.A, " ", r.Ksz, " ", r.k, " ", r.D, " ", r.c, " ", res, "\n");
  od;
end;
