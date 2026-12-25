#!/usr/bin/env python3
"""
check_axis_family_appears.py
============================
축 고정 족(n = 2^r, A = {A in GL(r+1,2) : l o A = l}, K = {v -> v + l(v) w : w in ker l})의 류가 나타나는지를 가리는 계산.
notes/2026-11-12_stabilizer_types.md 3절 "일반 n (5)"의 축 고정 족 정리를 시험한다.

정리. K-불변인 g : F_2^(r+1) -> {0,1} 은 {l = 1} 위에서 상수이고 {l = 0} = F_2^r 위에서는 임의의 g0 이다.
  g0 가 상수가 아니면 Stab_P(g) = Stab_{P0}(g)  (P0 = {l(b) = 0} 인 P 의 원소, 지수 2),
  Stab_{P0}(g) 는 Stab_{AGL(r,2)}(g0) 의 역상(핵 K)이다. 그래서 위수가 2^r |Stab_{AGL(r,2)}(g0)| 이다.
따라서 이 류가 나타난다 <=> AGL(r,2) 에 안정화군이 자명한 함수 g0 가 있다.

이 스크립트가 하는 일.
 1. r = 2, 3 에서 g0 전부(2^(2^r)개)와 {l = 1} 위의 상수 c = 0, 1 에 대해, 점의 색을 (l(x), g(x)) 로 한 F_2^(r+1) 의 평면 그래프의
    nauty 자기동형군의 위수가 2^r |Stab_{AGL(r,2)}(g0)| 와 같은지 견준다. r = 4 는 g0 를 무작위로 2,000개 뽑아 견준다.
    (색 l(x) 를 보존하는 AGL(r+1,2) 의 원소 전부가 P0 이다.)
 2. r = 6 에서 안정화군이 자명한 g0 를 무작위로 찾고(씨앗 고정) 같은 그래프의 자기동형군의 위수가 2^r = 64 인지 잰다.
    곧 n = 64 의 축 고정 군이 나타난다는 직접 점검이다 (P0 의 안정화군이 K 이고, 위의 논증이 지수 2 의 나머지 원소를 배제한다).

필요: pynauty.   실행: python3 -I scripts/check_axis_family_appears.py   (수 분)

2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import random
import time

import pynauty


def aut_order(nv, adj, colour_classes):
    cols = [c for c in colour_classes if c]
    g = pynauty.Graph(nv, directed=False, adjacency_dict=adj, vertex_coloring=cols)
    _, g1, g2, _, _ = pynauty.autgrp(g)
    return int(round(g1 * 10.0 ** g2))


_CACHE = {}


def planes_graph(m):
    """F_2^m 의 점, 점 쌍, 방향으로 만든 그래프. 색을 보존하는 자기동형군은 AGL(m,2) 의 부분군과 같다."""
    if m not in _CACHE:
        n2 = 1 << m
        pair_id = {}
        nv = n2
        for a in range(n2):
            for b in range(a + 1, n2):
                pair_id[(a, b)] = nv
                nv += 1
        dir_id = {d: nv + d - 1 for d in range(1, n2)}
        nv += n2 - 1
        adj = {i: [] for i in range(nv)}
        for (a, b), v in pair_id.items():
            adj[v] = [a, b, dir_id[a ^ b]]
        _CACHE[m] = (nv, adj, set(pair_id.values()), set(dir_id.values()))
    return _CACHE[m]


def stab_colouring(m, colour_of_point):
    """점 색칠(점 i 의 색 = colour_of_point[i])을 보존하는 AGL(m,2) 의 원소의 수."""
    nv, adj, pairs, dirs = planes_graph(m)
    classes = {}
    for i, c in enumerate(colour_of_point):
        classes.setdefault(c, set()).add(i)
    return aut_order(nv, adj, list(classes.values()) + [pairs, dirs])


def g_from_g0(r, g0, c):
    """F_2^(r+1) 위의 g: 비트 0 = l(x), 나머지 비트 = s (x >> 1). l = 0 이면 g0(s), l = 1 이면 상수 c."""
    return [g0[x >> 1] if (x & 1) == 0 else c for x in range(1 << (r + 1))]


def l_and_g(r, g0, c):
    g = g_from_g0(r, g0, c)
    return [(x & 1, g[x]) for x in range(1 << (r + 1))]


def validate(r, g0_list):
    bad = 0
    n = 0
    for g0 in g0_list:
        s0 = stab_colouring(r, g0)
        for c in (0, 1):
            n += 1
            sp = stab_colouring(r + 1, l_and_g(r, g0, c))
            if sp != (1 << r) * s0:
                bad += 1
    return n, bad


def main():
    print("# 축 고정 족: |Stab_{P0}(g)| = 2^r |Stab_{AGL(r,2)}(g0)| 의 시험")
    for r in (2, 3):
        t0 = time.time()
        g0s = [[(mask >> i) & 1 for i in range(1 << r)] for mask in range(1 << (1 << r))]
        n, bad = validate(r, g0s)
        print("r=%d (n=%d): g0 %d개 x 상수 2개 = %d개 중 어긋남 %d개 (%.1f초)" % (r, 1 << r, len(g0s), n, bad, time.time() - t0), flush=True)
    r = 4
    t0 = time.time()
    rng = random.Random(20261127)
    g0s = [[rng.randint(0, 1) for _ in range(1 << r)] for _ in range(2000)]
    n, bad = validate(r, g0s)
    print("r=%d (n=%d): 무작위 g0 %d개 x 상수 2개 = %d개 중 어긋남 %d개 (%.1f초)" % (r, 1 << r, len(g0s), n, bad, time.time() - t0), flush=True)
    r = 6
    t0 = time.time()
    rng = random.Random(20261127 + r)
    for t in range(1, 101):
        g0 = [rng.randint(0, 1) for _ in range(1 << r)]
        if stab_colouring(r, g0) == 1:
            break
    else:
        print("r=6: 자유로운 g0 를 못 찾음")
        return
    sp = stab_colouring(r + 1, l_and_g(r, g0, 0))
    print("r=%d (n=%d): 안정화군이 자명한 g0 를 %d번째 시도에 찾음 (|g0^{-1}(1)|=%d). F_2^%d 의 색칠 (l, g) 의 안정화군(P0)의 위수 = %d (K 의 위수 2^r = %d) (%.1f초)" % (
        r, 1 << r, t, sum(g0), r + 1, sp, 1 << r, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
