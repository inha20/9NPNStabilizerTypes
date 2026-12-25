#!/usr/bin/env python3
"""
check_reduced_criterion.py
==========================
노트 3절 "일반 n (5)"의 정리 E 와 보조정리 R(이 스크립트를 쓴 날에는 '정확한 판정(축소 판정)' 정리라 불렀다)을 n <= 7 에서 독립적으로 시험한다.
(정리 E 는 이 정리의 (a)–(c)를 "유형 (A_mu, K) 만의 성질"로 다시 쓴 것이다.)

정리 (노트 3절 "일반 n (5)").  H <= B_n 이 닫혀 있고 T = H ∩ Z_2^n, M: F_2^n -> F_2^m (m = n - dim T) 가 T 의 검사 행렬, 열 h_1..h_n,
mu = 열의 중복도 함수, A_mu = { A in GL(m,2) : mu∘A = mu } (열을 열로 보내는 선형 사상들), Gamma_mu = A_mu x| F_2^m (아핀 군),
K = H 가 F_2^m = F_2^n / T 위에 하는 작용의 상 (평행이동 없는 Gamma_mu 의 부분군) 이라 하자.  그러면
  (a) (T-좋은 색칠) g: F_2^m -> {0,1} 이 0 이 아닌 평행이동으로 안 변하면 (곧 평행이동 안정화군이 1) lambda = g∘M 의 B_n 안
      안정화군은 rho^{-1}(Stab_Gamma(g)) 이고 위수는 |T| |Pi_T| |Stab_Gamma(g)| 이다 (Pi_T = 같은 열끼리의 순열군, |Pi_T| = prod mu(v)!).
  (b) H 가 닫혀 있다 <=> Stab_Gamma(g_H) = K  (g_H = K 의 궤도마다 다른 값을 준 색칠).
  (c) H 가 나타난다 <=> K 에 불변인 어떤 g: F_2^m -> {0,1} 이 Stab_Gamma(g) = K 를 만족한다.
      (K 불변 색칠은 2^k 개.  Stab_Gamma(g) 가 K 보다 크면 g 는 '죽는다'.  g 가 죽는 것은 K 를 진짜로 품는 어떤 극소 위군 J = <K, gamma> 가
      g 를 고정할 때이고, 그것은 g 가 J 의 궤도 분할 위에서 상수일 때이다.)

이 스크립트는 두 가지를 한다.
  [lemma]   (a) 를 무작위 (T, g) 로 시험한다.  n = 3..7, 열을 무작위로(영 열·중복 포함, 부분공간/틀 모양 열 집합도 섞어서) 뽑고,
            g 를 무작위로 뽑아 (평행이동으로 변하지 않는 것만) 정확한 B_n 안정화군 위수(np_cegar.Cube.count_stab)와 |T||Pi_T||Stab_Gamma(g)| 를 비교한다.
  [classes] n = 2..7 의 닫힌 켤레류 전부 (표의 상태가 present / absent 인 줄) 마다 위 (b), (c) 로 닫힘과 나타남을 다시 판정해 표의 상태와 비교한다.
            T 는 H 의 꼭짓점 궤도 라벨의 평행이동 안정화군에서 얻는다 (닫힌 H 에서는 H ∩ Z_2^n 과 같다).
            'present' 는 무작위 K 불변 색칠을 뽑아 Stab_Gamma(g) 가 K 와 같은 것을 찾아 확인하고, 못 찾으면 (그리고 'absent' 는 언제나) 모든
            Gamma 의 원소 gamma 에서 <K,gamma> 의 궤도 분할을 모아 2^k 가지 색칠이 전부 죽는지 세어 판정한다.

사용: python3 -I scripts/check_reduced_criterion.py [--lemma 대략시행수] [--classes 2 3 4 5 6 7] --pipe <작업폴더> --n7 notes/stabilizer_types_n7_classes.tsv.gz
      (작업폴더 = scripts/run_bn_class_pipeline.sh 의 작업 폴더. classes_n2.tsv .. classes_n6.tsv 가 있다.  n=7 은 --n7 의 공개 표)
      시간: 코어 하나에서 3분쯤(저장된 출력 notes/check_reduced_criterion_output.txt 의 총 172초; n = 7 의 류 판정이 155초).

2026-11-16. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import gzip
import os
import sys
import time
from collections import Counter
from math import factorial

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.sparse.csgraph import connected_components

from bn_class_io import read_rows, gens_to_vp
from np_cegar import Cube


# ---------------------------------------------------------------------------------------------------------------------
# GF(2) 도우미
# ---------------------------------------------------------------------------------------------------------------------
def nullspace_gf2(rows, n):
    """정수 비트마스크 rows (F_2^n 의 벡터들) 에 모두 직교하는 벡터들의 기저."""
    piv = {}
    for r in rows:
        v = r
        while v:
            lead = v.bit_length() - 1
            if lead in piv:
                v ^= piv[lead]
            else:
                piv[lead] = v
                break
    leads = sorted(piv)
    for l in leads:
        for l2 in leads:
            if l2 != l and (piv[l2] >> l) & 1:
                piv[l2] ^= piv[l]
    free = [i for i in range(n) if i not in piv]
    basis = []
    for f in free:
        v = 1 << f
        for l in leads:
            if (piv[l] >> f) & 1:
                v |= 1 << l
        basis.append(v)
    return basis


def span_basis(vecs):
    """정수 비트마스크들의 생성 기저 (선행 비트가 다른 벡터들)."""
    piv = {}
    basis = []
    for t in vecs:
        v = t
        while v:
            lead = v.bit_length() - 1
            if lead in piv:
                v ^= piv[lead]
            else:
                piv[lead] = v
                basis.append(t)
                break
    return basis


def cols_from_translations(Tlist, n):
    """T (정수 목록, 부분공간) 의 검사 행렬의 열 h_0..h_{n-1} (m 비트 정수) 과 m."""
    Tb = span_basis(Tlist)
    rows = nullspace_gf2(Tb, n)
    m = len(rows)
    cols = [sum(((rows[j] >> i) & 1) << j for j in range(m)) for i in range(n)]
    return cols, m, len(Tb)


def syndromes(cols, n):
    X = np.arange(1 << n, dtype=np.int64)
    syn = np.zeros(1 << n, dtype=np.int64)
    for i in range(n):
        syn ^= ((X >> i) & 1) * cols[i]
    return syn


# ---------------------------------------------------------------------------------------------------------------------
# Gamma_mu = A_mu x| F_2^m 를 F_2^m 위의 순열 배열 (|Gamma| x 2^m) 로 만든다
# ---------------------------------------------------------------------------------------------------------------------
def build_gamma(cube, syn, m, cols):
    """(G, nA, piT): G[i] 는 Gamma_mu 의 i번째 원소를 F_2^m 의 점 위 순열(uint8 배열)로 쓴 것."""
    n, V, P = cube.n, cube.V, cube.P
    S = 1 << m
    X = cube.X
    rep = np.zeros(S, dtype=np.int64)
    rep[syn] = X                                       # 각 검사값 s 의 대표 꼭짓점
    sp = syn[cube.act.astype(np.int64)]                # sp[a][x] = syn[pi_a(x)]
    Rm = sp[:, rep[syn]]                               # 같은 검사값의 대표로 바꿔 넣은 것
    ok = (sp == Rm).all(axis=1)                        # pi_a 가 T 를 보존 (검사값에 잘 정의된 작용)
    nvalid = int(ok.sum())
    Aarr = np.unique(sp[ok][:, rep], axis=0)           # A_pi[s] = syn[pi(rep[s])]
    nA = Aarr.shape[0]
    piT = 1
    for v, mu in Counter(cols).items():
        piT *= factorial(mu)
    assert nvalid == nA * piT, (nvalid, nA, piT)
    b = np.arange(S, dtype=np.int64)
    G = (Aarr[:, None, :] ^ b[None, :, None]).reshape(nA * S, S).astype(np.uint8)
    return G, nA, piT


def stab_count(G, g):
    """g (길이 2^m 의 배열) 를 고정하는 Gamma 의 원소 수."""
    return int((g[G] == g[None, :]).all(axis=1).sum())


def trivial_translation_stab(g, S):
    s = np.arange(S, dtype=np.int64)
    for w in range(1, S):
        if np.array_equal(g[s ^ w], g):
            return False
    return True


# ---------------------------------------------------------------------------------------------------------------------
# 모든 2^k 색칠이 죽는지 (덮개 판정)
# ---------------------------------------------------------------------------------------------------------------------
def all_colourings_killed(G, orb, k, chunk=20000):
    """orb: F_2^m 의 점 -> K-궤도 번호 (0..k-1).  Gamma 의 각 원소 gamma 에서 간선 {(orb[s], orb[gamma s])} 의 연결 성분으로
    분할 rho(gamma) 를 만들고 (= <K,gamma> 의 궤도 분할), 어떤 rho 의 블록 합집합이 아닌 색칠이 있으면 그것이 살아남는 색칠이다.
    돌려주는 값: (모두 죽는가, 살아남는 색칠 하나 또는 None, 서로 다른 비자명 분할 수)."""
    if k > 24:
        return None, None, None
    nG, S = G.shape
    orb32 = orb.astype(np.int32)
    seen = set()
    for st in range(0, nG, chunk):
        Gc = G[st:st + chunk].astype(np.int64)
        codes = orb32[None, :] * k + orb32[Gc]
        B = np.zeros((Gc.shape[0], k * k), dtype=bool)
        B[np.arange(Gc.shape[0])[:, None], codes] = True
        B3 = B.reshape(-1, k, k)
        Sym = (B3 | B3.transpose(0, 2, 1)).reshape(Gc.shape[0], -1)
        for row in np.unique(np.packbits(Sym, axis=1), axis=0):
            seen.add(row.tobytes())
    parts = set()
    for rb in seen:
        arr = np.unpackbits(np.frombuffer(rb, dtype=np.uint8))[:k * k].reshape(k, k)
        nc, lab = connected_components(arr, directed=False)
        if nc == k:
            continue                                   # 자명한 분할 (gamma 가 K 의 궤도를 모두 고정)
        blocks = tuple(sorted(sum(1 << i for i in range(k) if lab[i] == c) for c in range(nc)))
        parts.add(blocks)
    killed = np.zeros(1 << k, dtype=bool)
    for blocks in sorted(parts, key=lambda bl: -len(bl)):
        arr = np.zeros(1, dtype=np.int64)
        for bmask in blocks:
            arr = np.concatenate([arr, arr | bmask])
        killed[arr] = True
        if killed.all():
            break
    if killed.all():
        return True, None, len(parts)
    free = int(np.flatnonzero(~killed)[0])
    return False, free, len(parts)


# ---------------------------------------------------------------------------------------------------------------------
# [lemma] 무작위 (T, g) 시험
# ---------------------------------------------------------------------------------------------------------------------
def random_columns(n, rng):
    """무작위 열 n 개 (m 비트).  m 이 정해지고 열이 F_2^m 을 생성하도록 뽑는다."""
    while True:
        m = int(rng.integers(1, n + 1))
        mode = int(rng.integers(0, 5))
        if mode == 0:
            cols = [int(rng.integers(0, 1 << m)) for _ in range(n)]
        elif mode == 1:                                # 작은 팔레트 + 중복
            pal = [int(rng.integers(1, 1 << m)) for _ in range(int(rng.integers(1, min(n, (1 << m) - 1) + 1)))]
            cols = [int(rng.choice(pal)) for _ in range(n)]
            if rng.random() < 0.3:
                cols[int(rng.integers(0, n))] = 0
        elif mode == 2:                                # 틀: e_1..e_m 과 e_1+..+e_m, 나머지는 중복
            fr = [1 << j for j in range(m)] + [(1 << m) - 1]
            cols = [fr[i % len(fr)] for i in range(n)]
            rng.shuffle(cols)
        elif mode == 3:                                # 부분공간의 0 이 아닌 점 전부 + 중복
            d = int(rng.integers(1, m + 1))
            basis = [int(rng.integers(1, 1 << m)) for _ in range(d)]
            pts = {0}
            for bv in basis:
                pts |= {p ^ bv for p in pts}
            pts = sorted(pts - {0}) or [1]
            cols = [pts[i % len(pts)] for i in range(n)]
            rng.shuffle(cols)
        else:                                          # 아핀 초평면: 마지막 좌표가 1 인 벡터들
            half = 1 << (m - 1)
            pts = [half | u for u in range(half)]
            cols = [pts[i % len(pts)] for i in range(n)]
            rng.shuffle(cols)
        # F_2^m 을 생성하는지 (행렬 계수 m) 확인: 열들의 기저 크기
        if len(span_basis([c for c in cols if c])) == m:
            return cols, m


def lemma_test(ns, trials, seed):
    rng = np.random.default_rng(seed)
    tot = bad = skip_nontgood = 0
    maxgam = 0
    for n in ns:
        cube = Cube(n)
        t0 = time.time()
        cn = bn = sn = 0
        for _ in range(trials):
            cols, m = random_columns(n, rng)
            syn = syndromes(cols, n)
            S = 1 << m
            G, nA, piT = build_gamma(cube, syn, m, cols)
            maxgam = max(maxgam, G.shape[0])
            dens = rng.random()
            g = (rng.random(S) < dens).astype(np.uint8)
            if not trivial_translation_stab(g, S):
                sn += 1
                continue
            lhs = cube.count_stab(g[syn])
            rhs = (1 << (n - m)) * piT * stab_count(G, g)
            cn += 1
            if lhs != rhs:
                bn += 1
                print("  불일치: n=%d m=%d cols=%s g=%s  |Stab_Bn|=%d, 예측 %d" % (n, m, cols, g.tolist(), lhs, rhs))
        print("[lemma] n=%d: T-좋은 색칠 %d 개 시험, 불일치 %d, (평행이동으로 변하는 색칠 %d 개는 건너뜀)  %.1f초" % (n, cn, bn, sn, time.time() - t0))
        tot += cn
        bad += bn
        skip_nontgood += sn
    print("[lemma] 합계: %d 개 시험, 불일치 %d (가장 큰 |Gamma| = %d)" % (tot, bad, maxgam))
    return bad


# ---------------------------------------------------------------------------------------------------------------------
# [classes] 닫힌 켤레류 전부
# ---------------------------------------------------------------------------------------------------------------------
def classes_test(n, path, rng, tries=24, verbose=False):
    cube = Cube(n)
    V = cube.V
    X = cube.X
    t0 = time.time()
    stats = Counter()
    mism = []
    cache = {}
    for (j, order, k, status, ng, vals, line) in read_rows(path):
        if status not in ("present", "absent"):
            continue
        gens = gens_to_vp(cube, vals, ng)
        lab, kk = cube.orbit_labels(gens)
        assert kk == k, (kk, k)
        Lm = lab[X[None, :] ^ X[:, None]]
        Tmask = (Lm == lab[None, :]).all(axis=1)
        Tlist = [int(t) for t in np.flatnonzero(Tmask)]
        dimT = len(Tlist).bit_length() - 1
        assert len(Tlist) == 1 << dimT
        cols, m, dimT2 = cols_from_translations(Tlist, n)
        assert dimT2 == dimT
        stats["classes"] += 1
        if m == 0:                                     # H = B_n 자신 (T = Z_2^n)
            pred = "present"
            stats["m=0"] += 1
            if pred != status:
                mism.append((n, j, status, pred, "m=0"))
            continue
        syn = syndromes(cols, n)
        S = 1 << m
        key = tuple(cols)
        if key not in cache:
            cache.clear()
            cache[key] = build_gamma(cube, syn, m, cols)
        G, nA, piT = cache[key]
        rep = np.zeros(S, dtype=np.int64)
        rep[syn] = X
        assert (lab == lab[rep[syn]]).all()            # 같은 T-잉여류의 꼭짓점은 같은 궤도
        labs_s = lab[rep]
        uq, orb = np.unique(labs_s, return_inverse=True)
        assert len(uq) == k
        Ksize, rem = divmod(order, (1 << (n - m)) * piT)
        assert rem == 0, (order, n, m, piT)
        # (b) 닫힘
        closed = stab_count(G, orb.astype(np.uint8)) == Ksize
        stats["closed_ok" if closed else "closed_BAD"] += 1
        if not closed:
            mism.append((n, j, status, "notclosed(reduced)", "closure"))
            continue
        # (c) 나타남
        pred = None
        for _ in range(tries):
            c = rng.integers(0, 2, size=k).astype(np.uint8)
            g = c[orb]
            if stab_count(G, g) == Ksize:
                pred = "present"
                stats["present_by_random"] += 1
                break
        if pred is None:
            allk, free, nparts = all_colourings_killed(G, orb, k)
            if allk is None:
                pred = "undetermined"
            elif allk:
                pred = "absent"
                stats["absent_by_cover"] += 1
            else:
                pred = "present"
                stats["present_by_cover"] += 1
                # 살아남는 색칠을 직접 확인
                c = np.array([(free >> i) & 1 for i in range(k)], dtype=np.uint8)
                assert stab_count(G, c[orb]) == Ksize
        if pred != status:
            mism.append((n, j, status, pred, "k=%d m=%d order=%d" % (k, m, order)))
        if verbose and status == "absent":
            print("  absent n=%d 번호 %d: m=%d k=%d |K|=%d |Gamma|=%d" % (n, j, m, k, Ksize, G.shape[0]))
    print("[classes] n=%d: 닫힌 류 %d 개 (닫힘 일치 %d, 불일치 %d); 나타남 판정: 무작위로 찾음 %d, 덮개로 present %d, 덮개로 absent %d;  표와 다른 것 %d 개  %.1f초"
          % (n, stats["classes"], stats["closed_ok"], stats["closed_BAD"], stats["present_by_random"],
             stats["present_by_cover"], stats["absent_by_cover"], len(mism), time.time() - t0))
    for mm in mism[:20]:
        print("   불일치:", mm)
    return len(mism)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lemma", type=int, default=0, help="n 마다 무작위 시행 수 (0 이면 건너뜀)")
    ap.add_argument("--lemma-n", type=int, nargs="*", default=[3, 4, 5, 6, 7])
    ap.add_argument("--classes", type=int, nargs="*", default=[])
    ap.add_argument("--pipe", default=None)
    ap.add_argument("--n7", default=None)
    ap.add_argument("--seed", type=int, default=20261116)
    ap.add_argument("--verbose", action="store_true")
    a = ap.parse_args()
    bad = 0
    if a.lemma:
        bad += lemma_test(a.lemma_n, a.lemma, a.seed)
    rng = np.random.default_rng(a.seed + 1)
    for n in a.classes:
        path = a.n7 if n == 7 else os.path.join(a.pipe, "classes_n%d.tsv" % n)
        bad += classes_test(n, path, rng, verbose=a.verbose)
    print("전체: 불일치 %d" % bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
