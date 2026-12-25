#!/usr/bin/env python3
"""
check_E_family_enum.py
======================
A = E_m (중심 w 를 가진 전단군, 위수 2^(m-1)) 일 때 P = F_2^m x| E_m (위수 2^(2m-1)) 안의 K 를
GAP 없이, 명시적인 식으로 나열하거나 무작위로 뽑아 닫힘과 나타남을 가린다.
노트 3절 "일반 n (5)" 의 정리 G("A = E_m 이면 안 나타나는 K 는 명제 F 의 꼴뿐")의 증명 단계들을 시험하고,
scripts/type_driven_absent.g 의 E_3, E_4, E_5 나열(류 9, 93, 2265개; 안 나타남 3, 28, 420개)을 독립으로 다시 센다.

표기. E_m = { I + w phi : phi in (F_2^m)^*, phi(w) = 0 } 이므로 P 의 원소는 x -> x + phi(x) w + t 이고 (phi, t) 로 쓴다.
곱은 (phi,t)(psi,s) = (phi+psi, t+s+phi(s) w), 두 원소의 교환자는 (0, (phi(s)+psi(t)) w).
K 는 K ∩ F_2^m = 1 인 부분군이므로 K = { (phi, c(phi)) : phi in Kbar } 이고 Kbar <= E_m ~ w^perp 는 위수 2^d 이다.
기저 phi_1..phi_d 에 대해 c_i = c(phi_i) 는 phi_i(c_i) = 0, phi_i(c_j) = phi_j(c_i) 를 만족하는 것(원소끼리 가환이고 위수 2)과 같다.
그러므로 K 의 개수는 (Kbar 의 개수) * 2^{d(d-1)/2} * 2^{(m-d) d} 이다(위의 식이 정하는 아핀 공간).
정규화군 N_P(K) = { (psi, s) : phi_i(s) = psi(c_i), i = 1..d } 는 독립인 선형 조건 d개이므로 위수 2^{2m-1-d} 이다.
P 가 2-군이므로 다음이 성립한다(정리 E 와 같은 말).
  닫힘      <=> N_P(K) \\ K 의 어떤 원소도 K-궤도를 모두 제자리에 두지 않는다,
  나타남    <=> K-궤도의 부분집합 S 가 있어서 N_P(K)/K 의 어떤 항등원 아닌 원소도 S 를 보존하지 않는다.
  후자는 위수 2 인 원소만 보면 된다(안정화군이 2-군이므로).  S 를 SAT 로 찾는다.
같은 d 의 K 는 모두 P-켤레류의 크기가 2^d 이므로 K 의 개수를 2^d 로 나누면 켤레류의 수이다.

사용 (저장소 맨 위 폴더에서):
  python3 -I scripts/check_E_family_enum.py --exhaustive 2 3 4 5          # E_2..E_5 의 모든 K (코어 하나에 1분 안팎)
  python3 -I scripts/check_E_family_enum.py --sample 6 --per-d 600 --seed 7    # 2분쯤
  python3 -I scripts/check_E_family_enum.py --sample 7 --per-d 200 --seed 3    # 1분 반쯤
  python3 -I scripts/check_E_family_enum.py --sample 8 --per-d 40 --seed 5     # 1분 반쯤
저장된 출력(notes/check_E_family_enum_output.txt)은 위 네 줄을 그대로 돌려 만들었다.
필요: numpy, python-sat (pip install numpy python-sat).
종료 코드 1: 식(정규화군의 위수, 궤도 수 식)이 어긋나거나, SAT 의 모형이 검증을 통과하지 못하거나,
             전수 열거의 합계가 GAP 의 값과 다르거나, 명제 F 의 꼴이 아닌 안 나타나는 K 가 나온 경우.
2026-11-27. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import itertools
import random
import sys
import time
from collections import Counter

import numpy as np
from pysat.solvers import Glucose4

W = 1  # 중심 w = 비트 0 (E_m 의 phi 는 phi(w) = 0 이라 짝수 정수로 나타낸다)

# scripts/type_driven_absent.g 의 출력(notes/type_driven_absent_gap_output_*.txt)에서 가져온 E_m 의 값: (K 류 수, 닫힌 K, 안 나타나는 K)
GAP_E = {2: (2, 2, 1), 3: (9, 9, 3), 4: (93, 93, 28), 5: (2265, 2265, 420)}
# 명제 F 의 개수에서 나온 a_m (notes/check_E_family_shape_output.txt): (2^(m-1)-1) a_m 이 안 나타나는 K 의 류 수
A_M = {2: 1, 3: 1, 4: 4, 5: 28, 6: 448, 7: 13888}


def make_par(m):
    return np.array([bin(i).count("1") & 1 for i in range(1 << m)], dtype=np.int64)


def mul(a, b, par):
    """(phi,t)(psi,s) = (phi+psi, t+s+phi(s) w)"""
    return (a[0] ^ b[0], a[1] ^ b[1] ^ (W if par[a[0] & b[1]] else 0))


def group_from_gens(gens, par):
    els = [(0, 0)]
    for g in gens:
        els = els + [mul(g, e, par) for e in els]
    return els


def subspaces(m):
    """Q^* = {짝수 정수 < 2^m} 의 부분공간을 차원별로 모두 낸다: 차원 -> [(기저 목록)]"""
    vecs = [u for u in range(0, 1 << m, 2)]
    out = {0: [()]}
    spans = {0: {frozenset([0]): ()}}
    for d in range(1, m):
        spans[d] = {}
        for sp, basis in spans[d - 1].items():
            for v in vecs:
                if v in sp:
                    continue
                new = frozenset(sp | {x ^ v for x in sp})
                if new not in spans[d]:
                    spans[d][new] = basis + (v,)
        out[d] = list(spans[d].values())
    return out


class Ctx:
    def __init__(self, m):
        self.m = m
        self.par = make_par(m)
        self.X = np.arange(1 << m, dtype=np.int64)
        psis = np.arange(0, 1 << m, 2, dtype=np.int64)
        self.PSI = np.repeat(psis, 1 << m)
        self.S = np.tile(self.X, len(psis))


def analyse(ctx, basis, cs):
    """K = <(phi_i, c_i)>.  반환: dict(closed, absent, k, sizes, free, brute)"""
    m, par, X = ctx.m, ctx.par, ctx.X
    d = len(basis)
    gens = [(basis[i], cs[i]) for i in range(d)]
    # 부분군의 조건 (시험)
    for i in range(d):
        assert par[basis[i] & cs[i]] == 0, "phi_i(c_i) != 0"
        for j in range(i):
            assert par[basis[i] & cs[j]] == par[basis[j] & cs[i]], "비가환"
    Kel = group_from_gens(gens, par)
    assert len(Kel) == (1 << d) and len({u for u, _ in Kel}) == (1 << d)
    labels = X.copy()
    for (u, t) in Kel:
        labels = np.minimum(labels, X ^ (par[u & X] * W) ^ t)
    reps = np.unique(labels)
    k = len(reps)
    pos = np.full(1 << m, -1, dtype=np.int64)
    pos[reps] = np.arange(k)
    orb = pos[labels]
    sizes = np.bincount(orb, minlength=k)
    assert sizes.sum() == (1 << m)
    # 정규화군
    mask = np.ones(len(ctx.PSI), dtype=bool)
    for i in range(d):
        mask &= (par[basis[i] & ctx.S] == par[ctx.PSI & cs[i]])
    PSI_N, S_N = ctx.PSI[mask], ctx.S[mask]
    nN = len(PSI_N)
    assert nN == 1 << (2 * m - 1 - d), ("정규화군의 위수", nN, 2 * m - 1 - d)
    img = reps[None, :] ^ (par[PSI_N[:, None] & reps[None, :]] * W) ^ S_N[:, None]
    Ps = orb[img]                                  # (|N|, k): 궤도 위의 순열
    # 정규화하므로 궤도를 궤도로 보낸다: 궤도의 다른 점으로 시험(무작위 한 점)
    r2 = np.random.randint(0, 1 << m, size=min(8, 1 << m))
    for x in r2:
        xi = x ^ (par[PSI_N & x] * W) ^ S_N
        assert (orb[xi] == Ps[:, orb[x]]).all(), "정규화가 아님"
    ident_rows = (Ps == np.arange(k)[None, :]).all(axis=1)
    nid = int(ident_rows.sum())
    assert nid >= 1 << d
    closed = (nid == 1 << d)
    # 구조 식 (정리 G 의 증명이 쓰는 것): K_0 = { phi : c(phi) in <w> }, 2^{d0} = 그런 원소의 수, e = m - d
    n0 = sum(1 for (u, tt) in Kel if tt in (0, W))
    d0 = n0.bit_length() - 1
    assert n0 == 1 << d0
    e = m - d
    assert k == (1 << (e - 1)) * ((1 << d0) + 1), ("궤도 수 식", k, e, d0)
    res = dict(d=d, k=k, closed=closed, absent=False, free=bool((sizes == (1 << d)).all()),
               sizes=tuple(sorted(sizes.tolist())), brute=None, d0=d0, e=e)
    assert res["free"] == (d0 == 0), "자유로움 <=> K_0 = 0"
    if not closed:
        return res
    uniq = np.unique(Ps, axis=0)
    assert len(uniq) == nN >> d, ("N/K 의 위수", len(uniq), nN >> d)
    ar = np.arange(k)
    # N/K 의 궤도: 쪼개진 것 하나(2^e 점), 합쳐진 것 2^{d0}-1개(2^{e-1} 점)
    orb_sz = {}
    for o in range(k):
        im = np.unique(uniq[:, o])
        orb_sz[int(im.min())] = len(im)
    want = sorted([1 << e] + [1 << (e - 1)] * ((1 << d0) - 1))
    assert sorted(orb_sz.values()) == want, ("N/K 의 궤도 크기", sorted(orb_sz.values()), want)
    split_pts = [o for o, s in orb_sz.items() if s == (1 << e)]
    assert len(split_pts) == 1
    sp = np.unique(uniq[:, split_pts[0]])
    # 쪼개진 궤도 위의 순열군의 통계: (고정점 수, g^2 의 고정점 수) 의 도수분포
    sub = uniq[:, sp]                                   # 원소마다 sp 위의 상(sp 는 정렬된 점 번호)
    idx = {int(p): i for i, p in enumerate(sp)}
    subi = np.vectorize(lambda x: idx[int(x)])(sub) if sub.size < 4000 else np.searchsorted(sp, sub)
    fx = (subi == np.arange(len(sp))[None, :]).sum(axis=1)
    g2 = np.take_along_axis(subi, subi, axis=1)
    fx2 = (g2 == np.arange(len(sp))[None, :]).sum(axis=1)
    res["split_stat"] = tuple(sorted(Counter(zip(fx.tolist(), fx2.tolist())).items()))
    sq = np.take_along_axis(uniq, uniq, axis=1)
    is_inv = (sq == ar[None, :]).all(axis=1) & (uniq != ar[None, :]).any(axis=1)
    invs = uniq[is_inv]
    pair_id = {}
    clauses = set()
    for g in invs:
        mv = np.nonzero(g > ar)[0]
        cl = tuple(sorted(pair_id.setdefault((int(o), int(g[o])), len(pair_id)) for o in mv))
        clauses.add(cl)
    sol = Glucose4()
    for (a, b), pid in pair_id.items():
        y = k + 1 + pid
        sol.add_clause([-y, a + 1, b + 1])
        sol.add_clause([-y, -(a + 1), -(b + 1)])
    for cl in clauses:
        sol.add_clause([k + 1 + p for p in cl])
    sat = sol.solve()
    if sat:
        model = set(l for l in sol.get_model() if l > 0)
        S = np.array([(o + 1) in model for o in range(k)])
        for g in uniq:
            if (g != ar).any():
                assert not np.array_equal(S[g], S), "SAT 모형이 항등원 아닌 원소에 보존된다"
    sol.delete()
    res["absent"] = not sat
    assert res["absent"] == (e == 2 and d0 == 0), ("정리 G 의 예측과 다르다", d, e, d0, res["absent"])
    if k <= 16:   # 전수 훑기로 다시 확인
        allS = ((np.arange(1 << k)[:, None] >> np.arange(k)[None, :]) & 1).astype(np.int8)
        fixed_some = np.zeros(1 << k, dtype=bool)
        for g in uniq:
            if (g != ar).any():
                fixed_some |= (allS[:, g] == allS).all(axis=1)
        brute_absent = bool(fixed_some.all())
        res["brute"] = brute_absent
        assert brute_absent == res["absent"], "SAT 와 전수 훑기가 다르다"
    return res


def enum_K(m):
    """모든 K (기저를 고정한 (Kbar, B, c) 와 1:1)."""
    par = make_par(m)
    X = range(1 << m)
    for d, bases in subspaces(m).items():
        for basis in bases:
            pairs = [(i, j) for i in range(d) for j in range(i)]
            for bits in itertools.product((0, 1), repeat=len(pairs)):
                B = [[0] * d for _ in range(d)]
                for (i, j), b in zip(pairs, bits):
                    B[i][j] = B[j][i] = b
                cand = [[c for c in X if all(par[basis[j] & c] == B[j][i] for j in range(d))] for i in range(d)]
                for cs in itertools.product(*cand):
                    yield basis, cs


def sample_K(m, d, rng):
    par = make_par(m)
    vecs = list(range(2, 1 << m, 2))
    while True:
        basis = tuple(rng.sample(vecs, d))
        sp = {0}
        ok = True
        for v in basis:
            if v in sp:
                ok = False
                break
            sp |= {x ^ v for x in sp}
        if ok:
            break
    B = [[0] * d for _ in range(d)]
    for i in range(d):
        for j in range(i):
            B[i][j] = B[j][i] = rng.randint(0, 1)
    cs = []
    for i in range(d):
        while True:
            c = rng.randrange(1 << m)
            if all(par[basis[j] & c] == B[j][i] for j in range(d)):
                cs.append(c)
                break
    return basis, tuple(cs)


def propF_shape(m, r):
    return r["d"] == m - 2 and r["free"] and r["k"] == 4


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exhaustive", type=int, nargs="*", default=[])
    ap.add_argument("--sample", type=int, nargs="*", default=[])
    ap.add_argument("--per-d", type=int, default=200)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    np.random.seed(args.seed)
    bad = 0
    ss = {}   # e -> 쪼개진 궤도 위의 통계의 집합 (정리 G 의 증명에서 e 만으로 정해진다고 한 것)
    for m in args.exhaustive:
        t0 = time.time()
        ctx = Ctx(m)
        stat = {}
        shapes = Counter()
        for basis, cs in enum_K(m):
            r = analyse(ctx, basis, cs)
            ss.setdefault(r["e"], set()).add(r["split_stat"])
            s = stat.setdefault(r["d"], [0, 0, 0])
            s[0] += 1
            s[1] += r["closed"]
            s[2] += r["absent"]
            if r["absent"]:
                shapes[(r["d"], r["k"], r["sizes"][0] if r["free"] else r["sizes"], r["free"])] += 1
                if not propF_shape(m, r):
                    bad += 1
        print("== m = %d, 모든 K (전수)  [%.1f초]" % (m, time.time() - t0))
        print("   d   K 개수   켤레류 수(=K 개수/2^d)   닫힌 류   안 나타나는 류")
        tot = [0, 0, 0]
        for d in sorted(stat):
            n, c, a = stat[d]
            assert n % (1 << d) == 0 and c % (1 << d) == 0 and a % (1 << d) == 0
            print("  %2d  %7d  %10d  %14d  %14d" % (d, n, n >> d, c >> d, a >> d))
            tot[0] += n >> d
            tot[1] += c >> d
            tot[2] += a >> d
        print("   합계 류: %d, 닫힌 %d, 안 나타남 %d" % tuple(tot))
        if m in GAP_E:
            ok = tuple(tot) == GAP_E[m]
            print("   GAP 의 E_%d 줄 (류 %d, 닫힘 %d, 안 나타남 %d) 와 %s" % ((m,) + GAP_E[m] + ("같다" if ok else "다르다",)))
            bad += (not ok)
        for sh, n in sorted(shapes.items(), key=str):
            print("   안 나타나는 K 의 모양 (d, k, 궤도 길이, 자유): %s -> 류 %d개" % (sh, n >> sh[0]))
        print("   명제 F 의 꼴(d = m-2, 자유, 궤도 4개)이 아닌 안 나타나는 K: %d개" % sum(n for sh, n in shapes.items() if not (sh[0] == m - 2 and sh[3] and sh[1] == 4)))
        if m in A_M:
            print("   명제 F 의 개수 (2^(m-1)-1) a_m = %d" % ((2 ** (m - 1) - 1) * A_M[m]))
    for m in args.sample:
        t0 = time.time()
        ctx = Ctx(m)
        rng = random.Random(args.seed * 1000 + m)
        print("== m = %d, 무작위 K (d 마다 %d개, 씨앗 %d)" % (m, args.per_d, args.seed))
        print("   d   뽑은 수  닫힌   안 나타남  (명제 F 가 예측하는 안 나타나는 비율)")
        shapes = Counter()
        for d in range(0, m):
            n = c = a = 0
            for _ in range(args.per_d):
                basis, cs = sample_K(m, d, rng)
                r = analyse(ctx, basis, cs)
                ss.setdefault(r["e"], set()).add(r["split_stat"])
                n += 1
                c += r["closed"]
                a += r["absent"]
                if r["absent"]:
                    shapes[(r["d"], r["k"], r["sizes"][0] if r["free"] else r["sizes"], r["free"])] += 1
                    if not propF_shape(m, r):
                        bad += 1
            pred = ""
            if d == m - 2 and m in A_M:
                pred = "%.4f = a_m / 2^((m-2)(m-1)/2)" % (A_M[m] / 2 ** ((m - 2) * (m - 1) // 2))
            elif d != m - 2:
                pred = "0"
            print("  %2d  %7d  %5d  %6d  %s" % (d, n, c, a, pred + ("  (뽑은 비율 %.4f)" % (a / n) if d == m - 2 else "")))
        for sh, n in sorted(shapes.items(), key=str):
            print("   안 나타난 K 의 모양 (d, k, 궤도 길이, 자유): %s -> %d개" % (sh, n))
        print("   명제 F 의 꼴이 아닌 안 나타난 K: %d개  [%.1f초]" % (sum(n for sh, n in shapes.items() if not (sh[0] == m - 2 and sh[3] and sh[1] == 4)), time.time() - t0))
    if ss:
        print("쪼개진 궤도 위의 순열군의 통계((고정점 수, g^2 의 고정점 수)의 도수분포)가 e = m - d 마다 몇 가지인가: %s"
              % {e: len(v) for e, v in sorted(ss.items())})
        bad += sum(1 for v in ss.values() if len(v) != 1)
    print("어긋남 %d개" % bad)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
