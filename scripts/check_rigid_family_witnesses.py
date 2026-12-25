#!/usr/bin/env python3
"""
check_rigid_family_witnesses.py
===============================
축 가족과 중심 가족(노트 3절 "일반 n (3)", "(4)")이 모든 매개변수에서 나타나는지를 정확한 판정(노트 3절 "일반 n (5)"의 정리 E; 이 스크립트를 쓴 날에는 '축소 판정 정리'라 불렀다)으로 가른 결과를 시험한다.

[축 가족]  r >= 1, n = 2^r.  열 h_i = (1, u_i) (u 는 F_2^r 의 점 전부), T = 확장 해밍 부호, K = { (a,s) -> (a, s + a t) : t in F_2^r },
           H = T x| K~ (위수 2^(n-1)).  Gamma_mu = { (a,s) -> (a + b_a, L s + a t + b_s) } (L in GL(r,2)),  꼭짓점 궤도 2^r + 1 개.
  K 불변 색칠은 g(0,s) = f(s), g(1,.) = 상수 꼴이고, 계산하면
      Stab_Gamma(g) = { (L, t, b_s) : (L, b_s) 가 f 를 보존 } 이어서 |Stab_Gamma(g)| = 2^r |Stab_AGL(r,2)(f)|  (f 가 상수가 아닐 때).
  그러므로 H 는 닫혀 있고, "H 가 나타난다 <=> AGL(r,2) 에 안정화군이 자명한 2-색칠 f: F_2^r -> {0,1} 이 있다".
  (r=2,3,4: |AGL(r,2)| > 2^(2^r) 이라 없다.  r=5: 없다 -- scripts/agl52_orbits.c 의 전수 열거, 노트 7절.  r=1: 있다.  r >= 6: 있다 -- 아래.)

[중심 가족]  m >= 2, n = 2^m - 1.  열 h_i = i + 1 (F_2^m 의 0 이 아닌 점 전부), T = 해밍 부호, u0 = 1,
           K = { v -> v + psi(v) u0 : psi(u0) = 0 } (위수 2^(m-1)), H = T x| K~.  Gamma_mu = AGL(m,2).  꼭짓점 궤도 2^(m-1) + 1 개:
           {0}, {u0}, 쌍 {v, v+u0}.  K 불변 색칠 g(0)=a, g(u0)=b, g({v,v+u0}) = f(v 의 류).
  "H 가 나타난다 <=> 어떤 K 불변 g 의 AGL(m,2) 안 안정화군이 정확히 K 이다."  m = 2..5 에서는 없다 (정규화군 몫의 판정, 노트 3절),
  m >= 6 에서는 있다 (아래의 증거와 계수).

이 스크립트가 하는 일
  [A1] r = 3 (n = 8): F_2^3 의 부분집합 F 256 개 전부에 대해 lambda_F(x) = [x 의 무게가 짝수이고 sum_{i in x} i in F] 의 B_8 안 안정화군 위수를
       (i) 정확한 계산(np_cegar.Cube.count_stab), (ii) 정리 E(축소 판정)의 Gamma 계산, (iii) 2^(n-r-1) 2^r |Stab_AGL(3,2)(F)| 로 세어 견준다.
       (F 의 평행이동 안정화군이 자명한 것만.)  H 의 닫힘(Stab_Gamma(g_H) = K)도 확인한다.
  [A2] (선택 --q16 N) r = 4 (n = 16): 무작위 F (|F| 홀수) N 개에 대해 색칠한 정육면체 Q_16 의 자동동형군 위수(pynauty)를 2^(n-r-1) 2^r |Stab_AGL(4,2)(F)| 와 견준다.
  [A3] r = 6, 7, 8 (n = 64, 128, 256): AGL(r,2) 안 안정화군이 자명한 F (곧 H 가 나타나게 하는 색칠)를 찾는다 (정확한 되짚기 stab_elements; r = 6, 7 은 nauty 로도).
  [B1] m = 3 (n = 7): K 불변 색칠 32 개 전부에 대해 같은 세 가지 계산을 견준다 (T-좋은 것만).  H 의 닫힘도 확인한다.
  [B2] (선택 --q15 N) m = 4 (n = 15): K 불변 색칠 중 a != b 인 것 N 개를 pynauty 로 견준다.
  [B3] m = 6, 7, 8, 9 (n = 63, 127, 255, 511): AGL(m,2) 안 안정화군이 정확히 K 인 색칠 G 를 찾는다 (정확한 되짚기; m = 6, 7 은 nauty 로도).
  [C]  큰 r, m 의 계수 부등식 (축: r^2 + r < 2^(r-2), r >= 9;  중심: m >= 10) 을 정수로 확인한다.

사용: python3 -u -I scripts/check_rigid_family_witnesses.py [--q16 N] [--q15 N] [--centre-m 6 7 ...]      (pynauty 필요: pip install pynauty)
      시간: 기본 실행(A1, B1, A3 의 r = 6, 7, 8, B3 의 m = 6, C)은 코어 하나에서 260초(A3 의 r = 7 의 nauty 가 240초). [A2] 한 개당 6분쯤, [B2] 한 개당 수 분.
            [B3] 의 m = 7, 8, 9 는 정확한 되짚기가 너무 오래 걸려(m = 7 을 19분 돌려도 끝나지 않았다) 기본값에서 뺐다. 필요하면 --centre-m 7 처럼 준다.
      저장된 출력: notes/check_rigid_family_witnesses_output.txt (명령: 기본 실행, 옵션 없음).

2026-11-16. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

from np_cegar import Cube
from pure_translation_absent import stab_elements
from check_reduced_criterion import build_gamma, stab_count, syndromes, trivial_translation_stab


# ---------------------------------------------------------------------------------------------------------------------
def axis_cols(r):
    n = 1 << r
    return n, [(1 << r) | i for i in range(n)]


def axis_g(r, F):
    """F: 길이 2^r 의 0/1 배열 -> F_2^(r+1) 위의 K 불변 색칠 g(0,s) = F[s], g(1,.) = 0 (점 번호 (a << r) | s)."""
    g = np.zeros(1 << (r + 1), dtype=np.uint8)
    g[:1 << r] = F
    return g


def centre_cols(m):
    n = (1 << m) - 1
    return n, [i + 1 for i in range(n)]


def centre_g(m, a, b, fvals):
    g = np.zeros(1 << m, dtype=np.uint8)
    g[0], g[1] = a, b
    for k in range(1, 1 << (m - 1)):
        g[2 * k] = g[2 * k + 1] = fvals[k - 1]
    return g


def in_K_centre(Lx, t, m):
    """아핀 변환 (Lx, t) 가 K = { v -> v + psi(v) u0 } 의 원소인가 (u0 = 1)."""
    N = 1 << m
    if t != 0 or int(Lx[1]) != 1:
        return False
    d = Lx ^ np.arange(N, dtype=np.int64)
    return bool(((d == 0) | (d == 1)).all())


# ---------------------------------------------------------------------------------------------------------------------
def check_small_axis(r):
    n, cols = axis_cols(r)
    m = r + 1
    cube = Cube(n)
    syn = syndromes(cols, n)
    G, nA, piT = build_gamma(cube, syn, m, cols)
    S = 1 << m
    print("[A1] r=%d (n=%d): |T| = 2^%d, |A_mu| = %d (= |AGL(%d,2)| = %d), |Gamma| = %d" %
          (r, n, n - m, nA, r, (1 << r) * int(np.prod([(1 << r) - (1 << i) for i in range(r)])), G.shape[0]), flush=True)
    # 닫힘: g_H = 점 (0,s) 마다 다른 값, (1,.) 한 값
    gH = np.zeros(S, dtype=np.uint8)
    gH[:1 << r] = np.arange(1, (1 << r) + 1)
    kH = stab_count(G, gH)
    print("     닫힘: |Stab_Gamma(g_H)| = %d, |K| = 2^%d = %d  -> %s" % (kH, r, 1 << r, "닫힘" if kH == (1 << r) else "닫히지 않음"), flush=True)
    assert kH == 1 << r
    tgood = bad = 0
    minS = None
    free = 0
    dist = {}
    for Fmask in range(1 << (1 << r)):
        F = np.array([(Fmask >> u) & 1 for u in range(1 << r)], dtype=np.uint8)
        g = axis_g(r, F)
        if not trivial_translation_stab(g, S):
            continue
        lam = g[syn]
        lhs = cube.count_stab(lam)
        via_gamma = (1 << (n - m)) * piT * stab_count(G, g)
        sf = len(stab_elements(F.astype(np.int64), r))
        via_agl = (1 << (n - r - 1)) * (1 << r) * sf
        tgood += 1
        dist[sf] = dist.get(sf, 0) + 1
        minS = sf if minS is None else min(minS, sf)
        if sf == 1:
            free += 1
        if not (lhs == via_gamma == via_agl):
            bad += 1
            print("     불일치: F=%s  정확 %d, Gamma %d, AGL %d" % (F.tolist(), lhs, via_gamma, via_agl))
    print("     F 256 개 중 평행이동 안정화군이 자명한 것 %d 개: 세 값이 모두 같지 않은 것 %d 개; |Stab_AGL(%d,2)(F)| 분포 %s; 자명한 것(곧 H 가 나타나게 하는 F) %d 개"
          % (tgood, bad, r, dict(sorted(dist.items())), free), flush=True)
    return bad


def check_small_centre(m):
    n, cols = centre_cols(m)
    cube = Cube(n)
    syn = syndromes(cols, n)
    G, nA, piT = build_gamma(cube, syn, m, cols)
    S = 1 << m
    glm = int(np.prod([(1 << m) - (1 << i) for i in range(m)]))
    print("[B1] m=%d (n=%d): |T| = 2^%d, |A_mu| = %d (= |GL(%d,2)| = %d), |Gamma| = %d" % (m, n, n - m, nA, m, glm, G.shape[0]), flush=True)
    gH = np.zeros(S, dtype=np.uint8)
    gH[0], gH[1] = 1, 2
    for k in range(1, 1 << (m - 1)):
        gH[2 * k] = gH[2 * k + 1] = k + 2
    kH = stab_count(G, gH)
    print("     닫힘: |Stab_Gamma(g_H)| = %d, |K| = 2^%d = %d  -> %s" % (kH, m - 1, 1 << (m - 1), "닫힘" if kH == (1 << (m - 1)) else "닫히지 않음"), flush=True)
    assert kH == 1 << (m - 1)
    tgood = bad = 0
    dist = {}
    for code in range(1 << ((1 << (m - 1)) + 1)):
        a, b = code & 1, (code >> 1) & 1
        fv = [(code >> (2 + j)) & 1 for j in range((1 << (m - 1)) - 1)]
        g = centre_g(m, a, b, fv)
        if not trivial_translation_stab(g, S):
            continue
        lhs = cube.count_stab(g[syn])
        via_gamma = (1 << (n - m)) * piT * stab_count(G, g)
        sg = len(stab_elements(g.astype(np.int64), m))
        via_agl = (1 << (n - m)) * sg
        tgood += 1
        dist[sg] = dist.get(sg, 0) + 1
        if not (lhs == via_gamma == via_agl):
            bad += 1
            print("     불일치: g=%s  정확 %d, Gamma %d, AGL %d" % (g.tolist(), lhs, via_gamma, via_agl))
    print("     K 불변 색칠 %d 개 중 평행이동 안정화군이 자명한 것 %d 개: 세 값이 같지 않은 것 %d 개; |Stab_AGL(%d,2)(g)| 분포 %s; |K| = %d 인 것(곧 H 가 나타나게 하는 g) %d 개"
          % (1 << ((1 << (m - 1)) + 1), tgood, bad, m, dict(sorted(dist.items())), 1 << (m - 1), dist.get(1 << (m - 1), 0)), flush=True)
    return bad


# ---------------------------------------------------------------------------------------------------------------------
def nauty_cube_order(n, lam):
    from pynauty import Graph, autgrp
    V = 1 << n
    adj = {v: [v ^ (1 << i) for i in range(n) if (v >> i) & 1 == 0] for v in range(V)}
    c1 = set(int(v) for v in np.flatnonzero(lam == 1))
    c0 = set(range(V)) - c1
    g = Graph(V, directed=False, adjacency_dict=adj, vertex_coloring=[c0, c1])
    gens, m1, m2, orbits, norb = autgrp(g)
    return int(round(m1 * 10 ** m2))


def q16_axis(count):
    r, n = 4, 16
    cols = axis_cols(r)[1]
    syn = syndromes(cols, n)
    rng = np.random.default_rng(5)
    done = 0
    while done < count:
        F = rng.integers(0, 2, size=n).astype(np.int64)
        if F.sum() % 2 == 0:
            continue
        t0 = time.time()
        sf = len(stab_elements(F, r))
        pred = (1 << (n - r - 1)) * (1 << r) * sf
        lam = (axis_g(r, F)[syn]).astype(np.int64)
        got = nauty_cube_order(n, lam)
        print("[A2] r=4 (n=16): F=%s  |Stab_AGL(4,2)(F)| = %d, 예측 |Stab_B16| = 2^%d * 2^%d * %d = %d, pynauty = %d  -> %s  (%.0f초)"
              % (F.tolist(), sf, n - r - 1, r, sf, pred, got, "일치" if pred == got else "불일치", time.time() - t0), flush=True)
        assert pred == got
        done += 1


def q15_centre(count):
    m, n = 4, 15
    cols = centre_cols(m)[1]
    syn = syndromes(cols, n)
    rng = np.random.default_rng(6)
    done = 0
    while done < count:
        a, b = (1, 0) if rng.random() < 0.5 else (0, 1)
        fv = rng.integers(0, 2, size=(1 << (m - 1)) - 1)
        g = centre_g(m, a, b, fv)
        if not trivial_translation_stab(g, 1 << m):
            continue
        t0 = time.time()
        sg = len(stab_elements(g.astype(np.int64), m))
        pred = (1 << (n - m)) * sg
        lam = g[syn].astype(np.int64)
        got = nauty_cube_order(n, lam)
        print("[B2] m=4 (n=15): g=%s  |Stab_AGL(4,2)(g)| = %d, 예측 |Stab_B15| = 2^%d * %d = %d, pynauty = %d  -> %s  (%.0f초)"
              % (g.tolist(), sg, n - m, sg, pred, got, "일치" if pred == got else "불일치", time.time() - t0), flush=True)
        assert pred == got
        done += 1


# ---------------------------------------------------------------------------------------------------------------------
def witnesses_axis(rs):
    from check_agl_free_witnesses_nauty import nauty_order
    for r in rs:
        t0 = time.time()
        seed = 0
        while True:
            f = np.random.default_rng(11 * 10 ** 6 + seed).integers(0, 2, size=1 << r)
            if len(stab_elements(f, r)) == 1:
                break
            seed += 1
        mask = sum(int(f[u]) << u for u in range(1 << r))
        line = "[A3] r=%d (n=%d): 씨앗 %d, |F| = %d, AGL(%d,2) 안 안정화군 위수 1 (되짚기)" % (r, 1 << r, seed, int(f.sum()), r)
        if r <= 7:
            o = nauty_order(f, r)
            line += ", nauty 위수 %d" % o
            assert o == 1
        print(line + "  (%.0f초)" % (time.time() - t0), flush=True)
        print("      F 의 지시함수 (u 번 점이 비트 u): 0x%x" % mask, flush=True)


def witnesses_centre(ms):
    from check_agl_free_witnesses_nauty import nauty_order
    for m in ms:
        t0 = time.time()
        seed = 0
        while True:
            rng = np.random.default_rng(12 * 10 ** 6 + seed)
            a, b = (1, 0) if rng.random() < 0.5 else (0, 1)
            fv = rng.integers(0, 2, size=(1 << (m - 1)) - 1)
            g = centre_g(m, a, b, fv)
            st = stab_elements(g.astype(np.int64), m)
            if len(st) == 1 << (m - 1) and all(in_K_centre(Lx, t, m) for Lx, t in st):
                break
            seed += 1
        mask = sum(int(g[u]) << u for u in range(1 << m))
        line = "[B3] m=%d (n=%d): 씨앗 %d, (a,b) = (%d,%d), |G| = %d, AGL(%d,2) 안 안정화군 위수 %d = |K| 이고 모두 K 의 원소 (되짚기)" % (m, (1 << m) - 1, seed, a, b, int(g.sum()), m, len(st))
        if m <= 7:
            o = nauty_order(g.astype(np.int64), m)
            line += ", nauty 위수 %d" % o
            assert o == 1 << (m - 1)
        print(line + "  (%.0f초)" % (time.time() - t0), flush=True)
        print("      G 의 지시함수 (점 v 가 비트 v): 0x%x" % mask, flush=True)


def counting():
    ok_axis = all(r * r + r < 2 ** (r - 2) for r in range(9, 2000))
    print("[C] 축: r^2 + r < 2^(r-2) 이 r = 9..1999 에서 모두 성립: %s  (r=9: %d < %d;  r=8: %d vs %d 은 성립하지 않는다)" %
          (ok_axis, 9 * 9 + 9, 2 ** 7, 8 * 8 + 8, 2 ** 6))
    assert ok_axis
    ok1 = all((m - 1) ** 2 - 2 ** (m - 3) <= -1 for m in range(10, 2000))
    ok2 = all(m + 1 - 2 ** (m - 2) <= -1 for m in range(5, 2000))
    print("[C] 중심: (m-1)^2 - 2^(m-3) <= -1 이 m = 10..1999 에서 성립: %s  (m=10: %d);  m + 1 - 2^(m-2) <= -1 이 m = 5..1999 에서 성립: %s" % (ok1, 81 - 128, ok2))
    assert ok1 and ok2
    print("     (r -> r+1 에서 2^(r-2) 는 정확히 2 배가 되고 r^2 + r 은 2 배 미만(2 배의 (r+2)/(2r) 배)이 되므로 r >= 9 에서 부등식이 계속 성립한다. 위 확인은 그 검산이다.)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q16", type=int, default=0)
    ap.add_argument("--q15", type=int, default=0)
    ap.add_argument("--only", default="A1,B1,A3,B3,C", help="실행할 부분 (쉼표로 구분): A1, B1, A2(--q16 필요), B2(--q15 필요), A3, B3, C")
    ap.add_argument("--axis-r", type=int, nargs="*", default=[6, 7, 8])
    ap.add_argument("--centre-m", type=int, nargs="*", default=[6])     # m = 7, 8, 9 의 정확한 되짚기는 너무 오래 걸린다(2026-11-25 에 m = 7 을 19분 돌려도 끝나지 않아 중단했다). m >= 7 은 check_centre_family_appears.py 와 노트의 계산이 맡는다
    a = ap.parse_args()
    parts = set(a.only.split(","))
    bad = 0
    t0 = time.time()
    if "A1" in parts:
        bad += check_small_axis(3)
    if "B1" in parts:
        bad += check_small_centre(3)
    if "A2" in parts and a.q16:
        q16_axis(a.q16)
    if "B2" in parts and a.q15:
        q15_centre(a.q15)
    if "A3" in parts:
        witnesses_axis(a.axis_r)
    if "B3" in parts:
        witnesses_centre(a.centre_m)
    if "C" in parts:
        counting()
    print("전체 불일치 %d  (%.0f초)" % (bad, time.time() - t0))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
