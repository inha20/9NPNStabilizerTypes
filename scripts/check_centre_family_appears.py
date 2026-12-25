#!/usr/bin/env python3
"""
check_centre_family_appears.py
==============================
중심 고정 족(n = 2^m - 1, A = GL(m,2), K = E_m = {v -> v + phi(v) w : phi(w) = 0})의 류가 나타나는지를 가리는 계산.
notes/2026-11-12_stabilizer_types.md 3절 "일반 n (5)"의 환원 보조정리를 시험하고 증인을 찾는다.

환원 (노트 3절 "일반 n (5)", 중심 고정 족 정리).  w = e_0, Q = F_2^m / <w>, r = m - 1, pi(x) = x >> 1.
J <= Q - {0} 마다 S_J = {w} u pi^{-1}(J) 로 두면 K-불변이고, K-불변 색칠 중 안정화군이 K 인 것은 (보색을 빼면) 모두 이 꼴이다.
  (a) Stab_{AGL(m,2)}(S_J) 는 Stab_{GL(r,2)}(J) 의 역상(위수 2^(m-1) * |Stab_{GL(r,2)}(J)|)을 품는다.
  (b) U_big(J) = { u in Q^* : h^(u) not in {0, 2} } 가 Q^* 를 생성하면 (h^ 는 1_J 의 Walsh 변환, h(0) = 0) 등호가 선다.
그러므로 (i) Stab_{GL(r,2)}(J) = 1 이고 (ii) U_big(J) 가 Q^* 를 생성하면 Stab_{AGL(m,2)}(S_J) = K 이고 류는 나타난다.
거꾸로 나타나면 (i) 이 성립해야 한다.

이 스크립트가 하는 일.
 1. m = 3, 4, 5 에서 J 전부(2^(2^r - 1)개)에 대해 Stab_{AGL(m,2)}(S_J) 의 위수를 nauty 로 직접 재고
    (ii) 가 성립하면 2^(m-1) |Stab_{GL(r,2)}(J)| 와 같은지 견준다 (환원 보조정리의 시험).
    (i) 을 만족하는 J 가 있는지도 센다 (r = 2, 3, 4 에서는 없다 -> m = 3, 4, 5 에서 안 나타난다).
 2. m = 6..11 에서 (i), (ii) 를 만족하는 J 를 무작위로 찾는다 (씨앗 고정). m = 6, 7 은 AGL(m,2) 의 평면 그래프를
    nauty 로 직접 만들어 Stab_{AGL(m,2)}(S_J) 의 위수가 2^(m-1) 인지도 잰다 (환원을 쓰지 않는 점검).
 3. (ii) 의 정확한 특징짓기를 시험한다: U_big(J) 가 Q^* 를 생성하지 못한다 <=> 어떤 q0 != 0 에 대해 모든 q 가 {0, q0} 밖이면
    1_J(q) = 1_J(q + q0) (J - {q0} 가 q0 만큼의 평행이동에 불변).  r = 2, 3, 4 에서는 J 전부, r = 5..8 에서는 무작위 J 와 일부러 만든 주기 J 로 견준다.
    이 특징짓기에서 P[(ii) 실패] <= (2^r - 1) 2^(1 - 2^(r-1)) 이 나온다 (노트 3절).
 4. m >= 10 (r >= 9) 의 합집합 한계: P[Stab_{GL(r,2)}(J) != 1] <= 2^(r^2 - 2^(r-2)),
    P[(ii) 실패] <= 2^(r + 1 - 2^(r-1)) 의 지수를 적는다.  (m = 6..10 은 위 2 의 명시적 증인으로 닫히고, 이 한계는 m >= 10 이 모두 나타남을 보인다.)

필요: pynauty, numpy.   실행: python3 -I scripts/check_centre_family_appears.py   (수 분, m = 10 까지;
 m = 11 은 PG(9,2) 의 점과 선 175,000 개짜리 밀집 그래프(약 4 GB)라 이 스크립트에서 뺐다.)

2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import random
import sys
import time

import numpy as np
import pynauty


def wht(a):
    """길이 2^r 정수 배열의 (부호 없는 정규화 없는) Walsh-Hadamard 변환."""
    a = np.array(a, dtype=np.int64)
    h = 1
    n = len(a)
    while h < n:
        a = a.reshape(-1, 2, h)
        x, y = a[:, 0, :].copy(), a[:, 1, :].copy()
        a[:, 0, :], a[:, 1, :] = x + y, x - y
        a = a.reshape(-1)
        h *= 2
    return a


def rank_f2(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def aut_order(nv, adj, colour_classes):
    cols = [c for c in colour_classes if c]
    g = pynauty.Graph(nv, directed=False, adjacency_dict=adj, vertex_coloring=cols)
    _, g1, g2, _, _ = pynauty.autgrp(g)
    return int(round(g1 * 10.0 ** g2))


_GL_GRAPH_CACHE = {}


def gl_graph(r):
    """PG(r-1,2): 점 = 0 이 아닌 벡터, 선 = {a, b, a+b}."""
    if r not in _GL_GRAPH_CACHE:
        N = 1 << r
        idx = {p: p - 1 for p in range(1, N)}
        lines = [(a, b, a ^ b) for a in range(1, N) for b in range(a + 1, N) if (a ^ b) > b]
        adj = {i: [] for i in range(N - 1 + len(lines))}
        for li, (a, b, c) in enumerate(lines):
            adj[N - 1 + li] = [idx[a], idx[b], idx[c]]
        _GL_GRAPH_CACHE[r] = (N - 1 + len(lines), adj, N - 1)
    return _GL_GRAPH_CACHE[r]


def stab_gl(J, r):
    """Stab_{GL(r,2)}(J) 의 위수 (J 는 0 이 아닌 벡터의 부분집합)."""
    nv, adj, npts = gl_graph(r)
    Js = set(J)
    c1 = {p - 1 for p in range(1, 1 << r) if p in Js}
    c2 = {p - 1 for p in range(1, 1 << r) if p not in Js}
    c3 = set(range(npts, nv))
    return aut_order(nv, adj, [c1, c2, c3])


_FULL_GRAPH_CACHE = {}


def full_graph(m):
    """F_2^m 의 점, 점 쌍, 방향. 색을 보존하는 자기동형군 = AGL(m,2) 의 원소 가운데 색칠을 보존하는 것."""
    if m not in _FULL_GRAPH_CACHE:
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
        _FULL_GRAPH_CACHE[m] = (nv, adj, set(pair_id.values()), set(dir_id.values()))
    return _FULL_GRAPH_CACHE[m]


def stab_agl(m, S):
    """Stab_{AGL(m,2)}(S) 의 위수 (S 는 F_2^m 의 부분집합)."""
    nv, adj, pairs, dirs = full_graph(m)
    n2 = 1 << m
    return aut_order(nv, adj, [set(S), set(range(n2)) - set(S), pairs, dirs])


def S_of_J(m, J):
    Js = set(J)
    return {1} | {x for x in range(1 << m) if (x >> 1) in Js}


def K_invariant(m, S):
    """K = E_m = <v -> v + v_j e_0 : j = 1..m-1> 로 S 가 불변인가."""
    return all(((x in S) == ((x ^ ((x >> j) & 1)) in S)) for j in range(1, m) for x in range(1 << m))


def spectrum(J, r):
    """(ii) 의 값: U_big = {u : h^(u) not in {0,2}} 의 F_2 계수와 크기."""
    h = np.ones(1 << r, dtype=np.int64)
    for q in J:
        h[q] = -1
    hh = wht(h)
    ubig = [u for u in range(1 << r) if hh[u] not in (0, 2)]
    return rank_f2(ubig), len(ubig)


def has_period(J, r):
    """어떤 q0 != 0 이 있어 모든 q (q not in {0, q0}) 에 대해 1_J(q) = 1_J(q ^ q0) 인가."""
    Js = set(J)
    N = 1 << r
    for q0 in range(1, N):
        ok = True
        for q in range(1, N):
            if q == q0:
                continue
            if (q in Js) != ((q ^ q0) in Js):
                ok = False
                break
        if ok:
            return True
    return False


def periodic_J(r, rng):
    """일부러 주기 q0 를 가진 J 를 만든다 (q0 도 J 에 들 수 있다)."""
    N = 1 << r
    q0 = rng.randrange(1, N)
    J = set()
    for q in range(1, N):
        if q == q0 or (q ^ q0) < q and (q ^ q0) != 0:
            continue
        if rng.random() < 0.5:
            J.add(q)
            if (q ^ q0) != 0:
                J.add(q ^ q0)
    if rng.random() < 0.5:
        J.add(q0)
    return sorted(J)


def check_period_lemma_random(r, n_each, seed):
    rng = random.Random(seed)
    N = 1 << r
    bad = 0
    n_per = 0
    for _ in range(n_each):
        J = [q for q in range(1, N) if rng.random() < 0.5]
        rk, _ = spectrum(J, r)
        if (rk < r) != has_period(J, r):
            bad += 1
    for _ in range(n_each):
        J = periodic_J(r, rng)
        rk, _ = spectrum(J, r)
        if not has_period(J, r):
            bad += 1          # 만든 J 가 주기를 안 가지면 만드는 코드의 오류
        n_per += 1
        if rk == r:
            bad += 1
    print("주기 특징짓기 (r=%d): 무작위 J %d개 + 주기 J %d개, 어긋남 %d개" % (r, n_each, n_per, bad), flush=True)
    return bad


def validate_small(m):
    r = m - 1
    N1 = (1 << r) - 1
    total = 1 << N1
    n_reg = 0          # (i) 을 만족하는 J
    n_ii_true = 0
    n_mismatch = 0     # (ii) 이 성립하는데 위수가 예측과 다른 것
    n_ii_false = 0
    n_ii_false_bigger = 0
    n_appears = 0      # Stab_AGL(S_J) 위수 = 2^(m-1)
    n_period_mismatch = 0   # (ii) 불만족과 '주기가 있음' 이 어긋나는 J
    for mask in range(total):
        J = [q for q in range(1, 1 << r) if (mask >> (q - 1)) & 1]
        sg = stab_gl(J, r)
        S = S_of_J(m, J)
        sa = stab_agl(m, S)
        rk, _ = spectrum(J, r)
        if (rk < r) != has_period(J, r):
            n_period_mismatch += 1
        if sg == 1:
            n_reg += 1
        if sa == (1 << (m - 1)):
            n_appears += 1
        pred = (1 << (m - 1)) * sg
        if rk == r:
            n_ii_true += 1
            if sa != pred:
                n_mismatch += 1
        else:
            n_ii_false += 1
            if sa != pred:
                n_ii_false_bigger += 1
        if sa < pred:
            raise SystemExit("역상이 안정화군에 들지 않음: m=%d J=%s" % (m, J))
    print("m=%d (r=%d): J %d개. (i) 만족 %d개, (ii) 만족 %d개(예측과 다른 것 %d개), (ii) 불만족 %d개(그 가운데 안정화군이 예측보다 큰 것 %d개), "
          "Stab_AGL(S_J) 위수가 2^(m-1) 인 J %d개; (ii) 불만족과 '주기 있음' 이 어긋나는 J %d개" % (
              m, r, total, n_reg, n_ii_true, n_mismatch, n_ii_false, n_ii_false_bigger, n_appears, n_period_mismatch), flush=True)


def search(r, seed, tries=400):
    rng = random.Random(seed)
    N = 1 << r
    for t in range(tries):
        J = [q for q in range(1, N) if rng.random() < 0.5]
        rk, nb = spectrum(J, r)
        if rk < r:
            continue
        if stab_gl(J, r) == 1:
            return J, t + 1, nb
    return None, tries, None


def main():
    print("# 중심 고정 족 환원 보조정리의 시험 (m = 3, 4, 5, J 전부)")
    for m in (3, 4, 5):
        t0 = time.time()
        validate_small(m)
        print("#   %.1f초" % (time.time() - t0), flush=True)
    print("# (ii) 의 주기 특징짓기 시험 (r = 5..8 은 무작위)")
    for r in (5, 6, 7, 8):
        t0 = time.time()
        check_period_lemma_random(r, 300 if r <= 6 else 100, 777 + r)
        print("#   %.1f초" % (time.time() - t0), flush=True)
    print("# 증인 찾기: (i) Stab_GL(J) = 1, (ii) U_big 가 생성")
    for m in range(6, 11):
        r = m - 1
        t0 = time.time()
        J, t, nb = search(r, 20261127 + r)
        if J is None:
            print("m=%d: 못 찾음" % m, flush=True)
            continue
        Js = set(J)
        bits = [1 if q in Js else 0 for q in range(1 << r)]
        hexs = "".join("%x" % sum(bits[4 * i + b] << b for b in range(4)) for i in range(len(bits) // 4))
        line = "m=%d (n=%d): 찾음 (%d번째 시도), |J|=%d, |U_big|=%d/%d, 0 에서 시작하는 지시 벡터(16진수 낮은 비트가 앞)=%s" % (
            m, (1 << m) - 1, t, len(J), nb, 1 << r, hexs if r <= 8 else "(생략, 씨앗 %d)" % (20261127 + r))
        print(line, flush=True)
        if m in (6, 7):
            S = S_of_J(m, J)
            inv = K_invariant(m, S)
            so = stab_agl(m, S)
            print("    평면 그래프 점검: |S|=%d, K 불변=%s, |Stab_AGL(%d,2)(S)|=%d (K 의 위수 2^(m-1)=%d)" % (len(S), inv, m, so, 1 << (m - 1)), flush=True)
        print("    %.1f초" % (time.time() - t0), flush=True)
    print("# 합집합 한계의 지수 (r = m - 1)")
    for r in range(8, 16):
        b1 = r * r - (1 << (r - 2))
        b2 = r + 1 - (1 << (r - 1))
        print("r=%d (m=%d): log2 P[Stab_GL(J) != 1] <= %d - %d = %d,  log2 P[(ii) 실패] <= %d + 1 - %d = %d  -> 합이 1 보다 %s" % (
            r, r + 1, r * r, 1 << (r - 2), b1, r, 1 << (r - 1), b2, "작다" if (2.0 ** b1 + 2.0 ** b2) < 1 else "크거나 같다 (이 r 에서는 증인으로 닫는다)"))


if __name__ == "__main__":
    main()
