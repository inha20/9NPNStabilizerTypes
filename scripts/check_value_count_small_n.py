#!/usr/bin/env python3
r"""
check_value_count_small_n.py
============================
B_n (n = 3, 4) 에서 닫힌 부분군 켤레류마다, 그 군을 안정화군으로 갖는 함수 {0,1}^n -> {0, ..., c-1} 이 있는 가장 작은 c 를 전수로 센다.
c <= 2 이면 부울 함수로 나타나는 군이다. 노트 3절 "일반 n (7)"의 "필요한 값의 수"가 B_n 안에서도 같은 일을 하는지 보는 독립 점검이다
(유형 쪽 계산은 scripts/analyze_local_cover.py).
c = 1 은 상수 함수의 안정화군인 B_n 자신뿐이다(꼭짓점 궤도가 하나인 닫힌 군; 아래 main 의 단언). 나머지 닫힌 류는 c = 2 부터 훑는다.

입력: scripts/export_bn_small_classes.g 의 출력(n = 3 과 n = 4 의 파일).
사용:  python3 -I scripts/check_value_count_small_n.py 내보낸파일_n3.txt 내보낸파일_n4.txt
방법: 류마다 H-궤도 위의 c-색칠(c^k 개)을 모두 훑어 B_n 안의 안정화군의 위수(원소 전체를 점마다 대 보아 센다)가 |H| 인 것이 있으면 c 개 값으로 나타난다.
      k 가 크면 c = 2 에서 먼저 나타난다(2^k <= 65536). c^k 가 7천만을 넘으면 '?' 로 쓴다.

2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import collections
import re
import sys
import time

import numpy as np


def parse(path):
    flat = re.sub(r"\s+", " ", open(path, encoding="utf-8").read())
    mm = re.search(r"# n = (\d+), \|B_n\| = (\d+)", flat)
    n, order = int(mm.group(1)), int(mm.group(2))
    classes = []
    for m in re.finditer(r"H (\d+) (\d+) (true|false) (\d+) (\[ \[.*?\] \])(?= H | # elements)", flat):
        ci, ordH, closed, k, orbs = m.groups()
        orbs = [[int(x) for x in re.findall(r"\d+", o)] for o in re.findall(r"\[ ([\d, ]+) \]", orbs)]
        classes.append(dict(ci=int(ci), order=int(ordH), closed=(closed == "true"), k=int(k), orbs=orbs))
    perms = [[int(x) for x in m.group(1).split(",")] for m in re.finditer(r"E \[ ([\d, ]+) \]", flat)]
    perms = np.array(perms, dtype=np.int16)
    assert perms.shape == (order, 2 ** n), "원소 수가 맞지 않음"
    assert all(len(c["orbs"]) == c["k"] for c in classes), "궤도 수가 맞지 않음"
    return n, classes, perms


def appears_with(cls, c, perms, chunk=20000):
    k, N = cls["k"], perms.shape[1]
    orb_of = np.zeros(N, dtype=np.int16)
    for i, o in enumerate(cls["orbs"]):
        for v in o:
            orb_of[v] = i
    total = c ** k
    for start in range(0, total, chunk):
        idx = np.arange(start, min(total, start + chunk), dtype=np.int64)
        cols = np.stack([(idx // (c ** o)) % c for o in range(k)], axis=1).astype(np.int8)
        F = cols[:, orb_of]
        cnt = np.zeros(F.shape[0], dtype=np.int32)
        for p in perms:
            cnt += (F[:, p] == F).all(axis=1)
        if (cnt == cls["order"]).any():
            return True
    return False


def main():
    for path in sys.argv[1:]:
        n, classes, perms = parse(path)
        t0 = time.time()
        closed = [c for c in classes if c["closed"]]
        cmin = {}
        for cls in closed:
            if cls["k"] == 1:
                # 꼭짓점 궤도가 하나이면 H-불변 함수는 상수뿐이므로 닫힌 H 는 B_n 자신이고, 값 하나(c = 1)로 나타난다.
                assert cls["order"] == len(perms), "k = 1 인 닫힌 군은 군 전체여야 한다"
                cmin[cls["ci"]] = 1
                continue
            res = None
            for c in range(2, cls["k"] + 1):
                if c ** cls["k"] > 70_000_000:
                    res = "?"
                    break
                if appears_with(cls, c, perms):
                    res = c
                    break
            cmin[cls["ci"]] = res
        dist = collections.Counter(cmin.values())
        cum = {}
        run = 0
        for c in sorted(v for v in dist if v != "?"):
            run += dist[c]
            cum[c] = run
        print("n=%d |B_n|=%d 부분군 켤레류 %d, 닫힌 류 %d" % (n, len(perms), len(classes), len(closed)))
        print("n=%d 닫힌 류의 최소 값의 수 분포 %s" % (n, ", ".join("%s: %d" % (k_, v) for k_, v in sorted(dist.items(), key=lambda kv: str(kv[0])))))
        print("n=%d 값 c 개 이하로 나타나는 닫힌 류의 수 %s" % (n, ", ".join("c <= %d: %d" % (k_, v) for k_, v in sorted(cum.items()))))
        for cls in closed:
            if cmin[cls["ci"]] not in (1, 2):    # c = 1, 2 인 류는 줄이 많아 적지 않는다(분포와 누적 수에 든다)
                print("n=%d 류 %d |H|=%d 꼭짓점 궤도 %d개 최소 값의 수 %s%s" % (
                    n, cls["ci"], cls["order"], cls["k"], cmin[cls["ci"]],
                    "  궤도 " + str(cls["orbs"]) if cmin[cls["ci"]] == 4 else ""))
        print("# n=%d 걸린 시간 %.1f초" % (n, time.time() - t0))


if __name__ == "__main__":
    main()
