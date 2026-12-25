#!/usr/bin/env python3
"""
check_agl_witnesses_bliss.py
============================
AGL(m,2) 안에서 함수(점집합)의 안정화군 위수를 igraph 의 BLISS 로 세어, m = 8 에서 찾은 "안정화군이 자명한 함수"와 가족의 증거를 다시 확인한다.
(scripts/check_agl_free_witnesses_nauty.py 의 nauty 는 m = 8 에서 평면 690,880 개의 밀집 그래프가 메모리를 넘어 쓸 수 없었다. BLISS 는 희소 그래프를 쓴다.)

방법: m >= 3 일 때 F_2^m 의 아핀 평면 (점 4개 {x, x+u, x+w, x+u+w}) 의 모임이 점집합 위의 Steiner 4중계이고 그 자기동형군이 AGL(m,2) 이다.
그래서 g 의 AGL(m,2) 안 안정화군의 위수 = 다음 색칠한 그래프의 자기동형군의 위수이다.
  꼭짓점 = 점 2^m 개 + 평면마다 하나, 간선 = 평면과 그 네 점, 색 = (g = 0 인 점 | g = 1 인 점 | 평면).

시험 1. m = 3, 4, 5, 6 에서 BLISS 의 위수가 정확한 되짚기 (pure_translation_absent.stab_elements) 의 위수와 같은가 (무작위 함수 여러 개, 그리고 대칭이 큰 함수).
시험 2. m = 7 에서 BLISS 가 nauty (check_agl_free_witnesses_nauty) 와 같은 위수를 내는가.
시험 3. m = 8:  (a) K = 1 인 경우의 증거(씨앗 규칙 3*10^6 + 씨앗, 되짚기로 안정화군이 자명한 함수),
               (b) 축 가족 r = 8 의 증거 (씨앗 규칙 11*10^6 + 씨앗),
               (c) 중심 가족 m = 8 의 증거 (씨앗 규칙 12*10^6 + 씨앗, 안정화군이 정확히 K) 를 BLISS 로 센다.

사용: python3 -u -I scripts/check_agl_witnesses_bliss.py      (pip install igraph pynauty)
      시간: 시험 1 약 590초(m=5 의 되짚기가 585초), 시험 2 의 nauty 약 113초, 시험 3 은 시간을 재지 않았다.
      2026-11-25 에 전체를 한 번 돌렸을 때 시험 2 직전에 exit 1 로 끝났고 원인을 찾지 못했다(시험 1 은 통과했고 m = 7 의 BLISS 를 따로 돌리면 0.2초).
      그래서 저장된 출력이 없다.
2026-11-16. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import igraph as ig

from pure_translation_absent import stab_elements
from check_rigid_family_witnesses import centre_g, in_K_centre

_PL = {}


def planes(m):
    if m in _PL:
        return _PL[m]
    N = 1 << m
    xs = np.arange(N, dtype=np.int64)
    out = []
    for x in range(N):
        y = xs[xs > x]
        for yy in y:
            z = xs[xs > yy]
            t = x ^ int(yy) ^ z
            keep = t > z
            zz = z[keep]
            tt = t[keep]
            for a, b in zip(zz.tolist(), tt.tolist()):
                out.append((x, int(yy), a, b))
    _PL[m] = out
    return out


def bliss_order(g, m):
    """g (길이 2^m 의 0/1 배열) 의 AGL(m,2) 안 안정화군의 위수 (BLISS)."""
    N = 1 << m
    P = planes(m)
    edges = []
    for i, q in enumerate(P):
        v = N + i
        for p in q:
            edges.append((v, p))
    colors = [int(g[x]) for x in range(N)] + [2] * len(P)
    G = ig.Graph(n=N + len(P), edges=edges)
    return int(G.count_automorphisms(color=colors))


def main():
    from check_agl_free_witnesses_nauty import nauty_order
    print("=== 시험 1: m = 3..6 에서 BLISS 와 되짚기의 위수 견주기 ===", flush=True)
    bad = tot = 0
    for m in (3, 4, 5, 6):
        t0 = time.time()
        N = 1 << m
        funcs = []
        for seed in range(12 if m <= 5 else 6):
            funcs.append(np.random.default_rng(9 * 10 ** 6 + 100 * m + seed).integers(0, 2, size=N))
        if m <= 5:
            for seed in range(6):
                r = np.random.default_rng(10 * 10 ** 6 + 100 * m + seed)
                small = r.integers(0, 2, size=1 << (m - 2))
                funcs.append(np.array([small[x & ((1 << (m - 2)) - 1)] for x in range(N)], dtype=np.int64))
            funcs.append(np.array([1 if (x >> 2) == 0 else 0 for x in range(N)], dtype=np.int64))
            pt = np.zeros(N, dtype=np.int64)
            pt[0] = 1
            funcs.append(pt)
        dist = {}
        for f in funcs:
            if m == 5 and len(stab_elements(f, m)) > 100000:
                continue
            a = bliss_order(f, m)
            b = len(stab_elements(f, m))
            tot += 1
            dist[b] = dist.get(b, 0) + 1
            if a != b:
                bad += 1
                print("  불일치 m=%d: BLISS %d, 되짚기 %d" % (m, a, b))
        print("  m=%d: 함수 %d개, 위수 분포 %s (%.1f초)" % (m, len(funcs), dict(sorted(dist.items())), time.time() - t0), flush=True)
    print("  불일치 %d개 / %d개" % (bad, tot))
    assert bad == 0

    print("=== 시험 2: m = 7 에서 BLISS 와 nauty ===", flush=True)
    t0 = time.time()
    seed = 0
    while True:
        gt = np.random.default_rng(3 * 10 ** 6 + seed).integers(0, 2, size=128)
        if len(stab_elements(gt, 7)) == 1:
            break
        seed += 1
    a = bliss_order(gt, 7)
    print("  m=7 씨앗 %d: BLISS 위수 %d (%.0f초)" % (seed, a, time.time() - t0), flush=True)
    b = nauty_order(gt, 7)
    print("             nauty 위수 %d (%.0f초)" % (b, time.time() - t0), flush=True)
    assert a == b == 1

    print("=== 시험 3: m = 8 ===", flush=True)
    t0 = time.time()
    seed = 0
    while True:
        gt = np.random.default_rng(3 * 10 ** 6 + seed).integers(0, 2, size=256)
        if len(stab_elements(gt, 8)) == 1:
            break
        seed += 1
    print("  (a) K = 1 의 증거: 씨앗 %d (되짚기로 안정화군 자명), |g^-1(1)| = %d" % (seed, int(gt.sum())), flush=True)
    a = bliss_order(gt, 8)
    print("      BLISS 안정화군 위수 = %d (%.0f초)" % (a, time.time() - t0), flush=True)
    assert a == 1
    f = np.random.default_rng(11 * 10 ** 6 + 0).integers(0, 2, size=256)
    a = bliss_order(f, 8)
    print("  (b) 축 가족 r = 8 의 증거: 씨앗 0, |F| = %d, BLISS 안정화군 위수 = %d (%.0f초)" % (int(f.sum()), a, time.time() - t0), flush=True)
    assert a == 1
    m = 8
    seed = 0
    while True:
        rng = np.random.default_rng(12 * 10 ** 6 + seed)
        aa, bb = (1, 0) if rng.random() < 0.5 else (0, 1)
        fv = rng.integers(0, 2, size=(1 << (m - 1)) - 1)
        g = centre_g(m, aa, bb, fv)
        st = stab_elements(g.astype(np.int64), m)
        if len(st) == 1 << (m - 1) and all(in_K_centre(Lx, t, m) for Lx, t in st):
            break
        seed += 1
    a = bliss_order(g.astype(np.int64), m)
    print("  (c) 중심 가족 m = 8 의 증거: 씨앗 %d, |G| = %d, 되짚기 위수 %d, BLISS 안정화군 위수 = %d = |K| = %d (%.0f초)" % (seed, int(g.sum()), len(st), a, 1 << (m - 1), time.time() - t0), flush=True)
    assert a == 1 << (m - 1)
    print("결과: 모두 일치")


if __name__ == "__main__":
    main()
