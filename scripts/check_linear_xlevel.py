#!/usr/bin/env python3
# scripts/check_linear_xlevel.py (Claude가 쓴 코드이고 저자 검토 전이다)
#
# H = Y (x) GL(W) <= GL(X (x) W)의 색칠 증명서를 X의 부분공간 격자만으로 센다(X = F_2^m, W = F_2^w, m != w, m <= 4).
# 쓰는 사실(노트 3절 (23)의 (14)):
#  (1) 텐서 t를 사상 t^: W* -> X로 읽고 col(t) = im t^라 하면 H-궤도는 col(t)의 Y-궤도(부분공간 차원 1..min(m,w))로 정해진다(보조정리 OW).
#  (2) 열공간이 Z인 z에 대해 #{p : col(p) <= A', col(z+p) <= B'} = q^{dim(A' 교 B')} [Z <= A' + B'] (q = 2^w)이고,
#      부분공간 격자의 뫼비우스 반전으로 열공간이 정확히 A, B인 개수 E(Z, A, B)(q)가 나온다(보조정리 E).
#      H-궤도 O_a, O_b 사이 교차수는 M[i][a][b] = sum_{A in calO_a, B in calO_b} E(Z_i, A, B)로 q의 다항식(차수 <= m)이다.
#  (3) 색칠 chi가 H-궤도에서 상수이면 Stab_G(chi)는 정련(점 u의 프로필 = {(chi(v), chi(u+v))}의 다중집합)의 안정 분할의 각 부류를 제자리에 둔다.
#  증명서 A(이산): 안정 분할이 H-궤도 분할과 같으면 Stab_G(chi) <= cl(H) = H.
#  증명서 B(Seg 분리 + X-좋음): (i) 안정 분할의 각 부류가 계수 1인 궤도들 안에 있거나 그것들과 서로소이고,
#      (ii) 부분공간 색칠의 GL(X)-안정자가 Y이면 Stab_G(chi)는 Seg(계수 1 텐서 집합)를 지키므로 보조정리 TS'/TS''에 의해 T = GL(X)(x)GL(W) 안에 들고,
#      T 안의 안정자는 Y (x) GL(W) = H이다.
# 두 증명서는 한 방향이다(서면 증명서가 없으면 모른다). 모드 "gen"은 q를 부정원으로 두고 다항식 항등식으로 정련하며(w > m에서만 뜻이 있다)
# 일반 증명서가 수치로도 서는 q의 하한(코시 상계)을 함께 낸다. 모드 q = 2^w는 그 q에서의 수치로 정련한다.
#
# 입력: scripts/export_linear_u_orbits.g의 출력(VEC, SUB, CLASS, ORB 줄). 수치 모드에서 내보내기의 MCAP은 min(m, w), 일반 모드에서는 m이어야 한다.
#
# 사용법:
#   python3 -I scripts/check_linear_xlevel.py selftest
#   python3 -I scripts/check_linear_xlevel.py run <내보낸 파일> <m> <gen | q> [--only 1,2,3] [--dump <파일>] [--summary] [--digits]
#   python3 -I scripts/check_linear_xlevel.py compare <내보낸 파일> <scripts/count_linear_closed_classes.g의 출력>   (류의 (|Y|, k, |N/Y|) 다중집합이 같은지 견준다)
#   --dump는 증명서 색칠을 GAP 목록 COLS(류 번호, 색 수, 궤도별 색, 종류, 궤도)로 쓴다(scripts/check_linear_xlevel_direct.g가 읽는다).
import argparse
import itertools
import random
import sys
import time

import numpy as np


# ---------------------------------------------------------------- 부분공간 격자
def subspaces_of(m):
    n = 1 << m
    found = {frozenset([0])}
    frontier = [frozenset([0])]
    while frontier:
        new = []
        for S in frontier:
            for v in range(1, n):
                if v not in S:
                    T = frozenset(S | {s ^ v for s in S})
                    if T not in found:
                        found.add(T)
                        new.append(T)
        frontier = new
    return sorted(found, key=lambda S: (len(S), sorted(S)))


class Lattice:
    def __init__(self, m):
        self.m = m
        self.subs = subspaces_of(m)
        self.n = len(self.subs)
        self.index = {S: i for i, S in enumerate(self.subs)}
        self.dim = [len(S).bit_length() - 1 for S in self.subs]
        n = self.n
        self.sumidx = np.zeros((n, n), dtype=np.int32)
        self.capdim = np.zeros((n, n), dtype=np.int32)
        for i, S in enumerate(self.subs):
            for j, T in enumerate(self.subs):
                U = frozenset(s ^ t for s in S for t in T)
                self.sumidx[i, j] = self.index[U]
                self.capdim[i, j] = len(S & T).bit_length() - 1
        # 뫼비우스 행렬 Mu[A][A'] = mu(A', A) = (-1)^d 2^{d(d-1)/2} (A' <= A, d = dim A - dim A')
        self.Mu = np.zeros((n, n), dtype=np.int64)
        for a, S in enumerate(self.subs):
            for b, T in enumerate(self.subs):
                if T <= S:
                    d = self.dim[a] - self.dim[b]
                    self.Mu[a, b] = (-1) ** d * (1 << (d * (d - 1) // 2))
        self._E = {}
        self._gl = None

    def E_coeffs(self, z):
        """부분공간 z(격자 색인)에 대해 E(Z, A, B)(q) = sum_d E[d][A][B] q^d의 계수 배열(모양 (m+1, n, n))."""
        if z in self._E:
            return self._E[z]
        n, m = self.n, self.m
        Zs = self.subs[z]
        contains = np.zeros((n, n), dtype=bool)
        for i in range(n):
            for j in range(n):
                contains[i, j] = Zs <= self.subs[self.sumidx[i, j]]
        res = []
        for d in range(m + 1):
            I = (contains & (self.capdim == d)).astype(np.int64)
            res.append(self.Mu @ I @ self.Mu.T)
        self._E[z] = np.array(res)
        return self._E[z]

    def gl_perms(self):
        """GL(m,2)의 모든 원소가 격자 부분공간에 주는 치환(행: 원소, 열: 부분공간 색인)."""
        if self._gl is not None:
            return self._gl
        m = self.m
        n = 1 << m
        perms = []
        for cols in itertools.product(range(1, n), repeat=m):
            span = {0}
            ok = True
            for c in cols:
                if c in span:
                    ok = False
                    break
                span |= {s ^ c for s in span}
            if not ok:
                continue
            img = [0] * n
            for v in range(n):
                x = 0
                for j in range(m):
                    if (v >> j) & 1:
                        x ^= cols[j]
                img[v] = x
            perms.append([self.index[frozenset(img[s] for s in S)] for S in self.subs])
        self._gl = np.array(perms, dtype=np.int32)
        return self._gl


# ---------------------------------------------------------------- 입력(scripts/export_linear_u_orbits.g의 출력)
def load_export(path):
    veccode, subs, classes = {}, {}, []
    cur = None
    for ln in open(path, encoding="utf-8"):
        ln = ln.strip()
        if ln.startswith("VEC "):
            _, i, c = ln.split()
            veccode[int(i)] = int(c)
        elif ln.startswith("SUB "):
            parts = ln.split(None, 3)
            subs[int(parts[1])] = (int(parts[2]), eval(parts[3].replace(" ", "")))
        elif ln.startswith("CLASS "):
            toks = ln.split()
            cur = {"id": int(toks[1]), "Y": int(toks[2].split("=")[1]), "k": int(toks[3].split("=")[1]),
                   "nh": int(toks[4].split("=")[1]), "D": int(toks[5].split("=")[1]), "orbs": []}
            classes.append(cur)
        elif ln.startswith("ORB "):
            cur["orbs"].append(eval(ln[4:].replace(" ", "")))
    return veccode, subs, classes


def orbit_lattice_ids(L, veccode, subs, orbs):
    out = []
    for o in orbs:
        ids = []
        for s in o:
            dim, vs = subs[s]
            ids.append(L.index[frozenset([0] + [veccode[v] for v in vs])])
        out.append(ids)
    return out


# ---------------------------------------------------------------- 교차수
def build_M(L, orbs):
    """계수 배열 Mc[d][i][a][b]: M[i][a][b](q) = sum_d Mc[d][i][a][b] q^d."""
    m, n = L.m, L.n
    k = len(orbs)
    Ind = np.zeros((k, n), dtype=np.int64)
    for a, o in enumerate(orbs):
        for s in o:
            Ind[a, s] = 1
    Mc = np.zeros((m + 1, k, k, k), dtype=np.int64)
    for i, o in enumerate(orbs):
        E = L.E_coeffs(o[0])
        for d in range(m + 1):
            Mc[d, i] = Ind @ E[d] @ Ind.T
    return Mc


def poly_orbit_size(L, orbs, a):
    """궤도 a의 크기를 q의 다항식 계수(길이 m+1)로: |calO_a| * prod_{i<d}(q - 2^i)."""
    d = L.dim[orbs[a][0]]
    co = [1]
    for i in range(d):
        new = [0] * (len(co) + 1)
        for j, c in enumerate(co):
            new[j + 1] += c
            new[j] -= (1 << i) * c
        co = new
    out = [0] * (L.m + 1)
    for j, c in enumerate(co):
        out[j] = c * len(orbs[a])
    return out


def check_identities(L, orbs, Mc, q=None):
    """행 합과 삼조 대칭을 확인한다. q가 None이면 q의 다항식 항등식으로, 아니면 q = 2^w에서의 수치로(w < m이면 이쪽만 성립한다).
    sum_b M[i][a][b] = |O_a| - [i = a], |O_i| M[i][a][b] = |O_a| M[a][i][b]."""
    m = L.m
    k = len(orbs)
    size = [poly_orbit_size(L, orbs, a) for a in range(k)]

    def ev(co):
        if q is None:
            return [int(x) for x in co]
        return [sum(int(co[d]) * q ** d for d in range(len(co)))]

    def mul(p, q_):
        if q is None:
            r = [0] * (2 * m + 1)
            for x in range(m + 1):
                for y in range(m + 1):
                    r[x + y] += int(p[x]) * int(q_[y])
            return r
        return [ev(p)[0] * ev(q_)[0]]

    for i in range(k):
        for a in range(k):
            lhs = ev(Mc[:, i, a, :].sum(axis=1))
            rhs = ev(size[a])
            if i == a:
                rhs[0] -= 1
            assert lhs == rhs, ("행 합", i, a)
    for i in range(k):
        for a in range(i + 1, k):
            for b in range(k):
                assert mul(size[i], Mc[:, i, a, b]) == mul(size[a], Mc[:, a, i, b]), ("삼조 대칭", i, a, b)


# ---------------------------------------------------------------- 정련
def cauchy_bound(coefs):
    nz = [d for d, c in enumerate(coefs) if c != 0]
    if not nz:
        return 0.0
    t = max(nz)
    if t == 0:
        return 0.0
    lead = abs(coefs[t])
    return 1.0 + max(abs(coefs[d]) / lead for d in range(t))


def refine(Mc, col, q=None, track=False):
    """색 분할(길이 k 목록)을 더 나뉘지 않을 때까지 정련한다. q가 None이면 일반 q(다항식 항등), 아니면 q에서의 수치.
    (안정 분할(목록), q0)를 돌려준다. track이면 q0는 일반 q 분리가 수치로도 서는 q의 하한이다."""
    k = Mc.shape[1]
    D1 = Mc.shape[0]
    if q is not None:
        assert q ** (D1 - 1) < (1 << 60)
        M = sum(Mc[d] * (q ** d) for d in range(D1))[None]
    else:
        M = Mc
    c = list(col)
    q0 = 0.0
    while True:
        vals = sorted(set(c))
        c = [vals.index(x) for x in c]
        ncl = len(vals)
        if ncl == k:
            return c, q0
        C = np.zeros((k, ncl), dtype=np.int64)
        for a_ in range(k):
            C[a_, c[a_]] = 1
        P = np.einsum('diab,ac,bf->dicf', M, C, C, optimize=True)
        sig, newc = {}, []
        for i in range(k):
            key = (c[i], P[:, i].tobytes())
            if key not in sig:
                sig[key] = len(sig)
            newc.append(sig[key])
        if len(sig) == ncl:
            return c, q0
        if track and q is None:
            reps = {}
            for i in range(k):
                reps.setdefault(newc[i], i)
            byold = {}
            for nc_, i in reps.items():
                byold.setdefault(c[i], []).append(i)
            for old, lst in byold.items():
                for x, y in itertools.combinations(lst, 2):
                    diff = P[:, x] - P[:, y]
                    best = None
                    for c1 in range(ncl):
                        for c2 in range(ncl):
                            co = [int(diff[d, c1, c2]) for d in range(D1)]
                            if any(co):
                                b = cauchy_bound(co)
                                if best is None or b < best:
                                    best = b
                    q0 = max(q0, best if best is not None else 0.0)
        c = newc


def x_good(L, orbs, gl, col, ysize):
    """부분공간 색칠(궤도 색칠에서 유도)의 GL(X)-안정자 위수가 |Y|인가."""
    colsub = np.full(L.n, -1, dtype=np.int32)
    for a, o in enumerate(orbs):
        for s in o:
            colsub[s] = col[a]
    cnt = int((colsub[gl] == colsub[None, :]).all(axis=1).sum())
    return cnt == ysize


def classify(col_stable, dims):
    """안정 분할이 이산이면 "이산", Seg(계수 1인 궤도들의 합집합)를 가르면 "Seg분리", 아니면 None."""
    k = len(dims)
    if len(set(col_stable)) == k:
        return "이산"
    byclass = {}
    for a in range(k):
        byclass.setdefault(col_stable[a], []).append(dims[a])
    for c, ds in byclass.items():
        if (1 in ds) and any(d > 1 for d in ds):
            return None
    return "Seg분리"


def search(L, orbs, Mc, ysize, gl, ncol, q=None, exhaustive_limit=16, tries=20000, seed=1, tmax=600.0):
    """ncol색 색칠 가운데 증명서가 서는 것을 찾는다. ((색칠, 종류, q0), 시도 수, 상태) (상태는 "찾음", "없음", "시간")."""
    t0 = time.time()
    k = len(orbs)
    dims = [L.dim[o[0]] for o in orbs]
    rng = random.Random(seed)
    ntry = 0
    if ncol == 2 and k <= exhaustive_limit:
        gen = ([(mask >> j) & 1 for j in range(k)] for mask in range(1, 1 << (k - 1)))
    elif ncol == 3 and k <= 10:
        gen = (list(t) for t in itertools.product(range(3), repeat=k) if t[0] == 0 and len(set(t)) == 3)
    else:
        def rg():
            for _ in range(tries):
                col = [rng.randrange(ncol) for _ in range(k)]
                if len(set(col)) == ncol:
                    yield col
        gen = rg()
    for col in gen:
        if time.time() - t0 > tmax:
            return None, ntry, "시간"
        if not x_good(L, orbs, gl, col, ysize):
            continue
        ntry += 1
        st, q0 = refine(Mc, col, q, track=False)
        kind = classify(st, dims)
        if kind is not None:
            st2, q0 = refine(Mc, col, q, track=(q is None))
            return (col, kind, q0), ntry, "찾음"
    return None, ntry, "없음"


# ---------------------------------------------------------------- 점검과 실행
def brute_counts(m, w, Zcols):
    """전수: m x w 행렬 P(열이 W*의 기저의 상)마다 (col(P), col(Z + P))를 모아 {(A, B): 개수}를 돌려준다. 벡터는 부호(정수)."""
    n = 1 << m
    cnt = {}
    for cols in itertools.product(range(n), repeat=w):
        span = {0}
        for c in cols:
            span |= {s ^ c for s in span}
        span2 = {0}
        for c, zc in zip(cols, Zcols):
            span2 |= {s ^ (c ^ zc) for s in span2}
        key = (frozenset(span), frozenset(span2))
        cnt[key] = cnt.get(key, 0) + 1
    return cnt


def self_test(m, w):
    """보조정리 E의 식을 전수 계산과 대조한다(모든 Z, A, B 삼조; A, B는 영공간을 뺀 모든 부분공간)."""
    L = Lattice(m)
    q = 2 ** w
    bad = tot = 0
    n = L.n
    for z in range(1, n):
        Zs = L.subs[z]
        dz = L.dim[z]
        if dz > w:
            continue
        basis = []
        span = {0}
        for v in sorted(Zs):
            if v not in span:
                basis.append(v)
                span |= {s ^ v for s in span}
        Zcols = basis + [0] * (w - dz)
        cnt = brute_counts(m, w, Zcols)
        Ec = L.E_coeffs(z)
        for a in range(1, n):
            for b in range(1, n):
                formula = sum(int(Ec[d][a][b]) * q ** d for d in range(m + 1))
                brute = cnt.get((L.subs[a], L.subs[b]), 0)
                tot += 1
                if formula != brute:
                    bad += 1
                    if bad <= 5:
                        print("불일치", (m, w), "Z", sorted(Zs), "A", sorted(L.subs[a]), "B", sorted(L.subs[b]), "공식", formula, "전수", brute)
    return tot, bad


def digits(col):
    return "".join(str(c) for c in col)


def run(path, m, q, only=None, dump=None, summary=False, show_digits=False, ncols=(2, 3), tmax=600.0):
    assert m in (2, 3, 4), "X의 모든 GL 원소를 나열하므로 m <= 4만 다룬다"
    veccode, subs, classes = load_export(path)
    maxdim = max(d for d, _ in subs.values())
    if q is None:
        assert maxdim == m, "일반 모드의 내보내기는 MCAP = m이어야 한다(w > m)"
        mode = "일반 q (w > m)"
    else:
        w = q.bit_length() - 1
        assert q == (1 << w) and w != m and maxdim == min(m, w), "수치 모드의 내보내기는 MCAP = min(m, w), w != m이어야 한다"
        mode = "q = %d (w = %d)" % (q, w)
    print("# 입력 %s, m = %d, 모드 %s, 류 %d개" % (path, m, mode, len(classes)))
    L = Lattice(m)
    gl = L.gl_perms()
    fh = None
    if dump is not None:
        fh = open(dump, "w", encoding="utf-8")
        fh.write("COLS := [\n")
    tally = {}
    fails = []
    q0max = 0.0
    for cl in classes:
        if only and cl["id"] not in only:
            continue
        orbs = orbit_lattice_ids(L, veccode, subs, cl["orbs"])
        Mc = build_M(L, orbs)
        check_identities(L, orbs, Mc, q)
        res = None
        status = ""
        ntry = 0
        for nc in ncols:
            r, ntry, status = search(L, orbs, Mc, cl["Y"], gl, nc, q=q, tmax=tmax)
            if r is not None:
                res = (nc, r)
                break
        key = (cl["D"], res[0] if res else None, res[1][1] if res else None)
        tally[key] = tally.get(key, 0) + 1
        if res is None:
            fails.append(cl["id"])
            if not summary:
                print("류 %d |Y|=%d k=%d |N/Y|=%d D=%d: %d색 이하 증명서 없음(%s, X-좋은 시도 %d)" % (cl["id"], cl["Y"], len(orbs), cl["nh"], cl["D"], max(ncols), status, ntry))
        else:
            nc, (col, kind, q0) = res
            if q is None:
                q0max = max(q0max, q0)
            if fh is not None:
                fh.write("[ %d, %d, %s, \"%s\", %s ],\n" % (cl["id"], nc, str([c + 1 for c in col]), kind, str(cl["orbs"])))
            if not summary:
                where = "q > %.1f" % q0 if q is None else "q = %d" % q
                print("류 %d |Y|=%d k=%d |N/Y|=%d D=%d: %d색 %s 증명서 (%s)%s" % (cl["id"], cl["Y"], len(orbs), cl["nh"], cl["D"], nc, kind, where, (" 색칠 " + digits(col)) if show_digits else ""))
        sys.stdout.flush()
    if fh is not None:
        fh.write("];\n")
        fh.close()
    print("# 요약: (D, 색 수, 종류)별 류 수")
    for key in sorted(tally, key=lambda x: (x[0], x[1] or 9, str(x[2]))):
        print("#   D=%d, %s: %d" % (key[0], ("%d색 %s 증명서" % (key[1], key[2])) if key[1] else "증명서 없음", tally[key]))
    if fails:
        print("# 증명서가 없는 류:", fails)
    if q is None and not fails:
        wmin = 1
        while 2 ** wmin <= q0max:
            wmin += 1
        print("# 일반 증명서가 수치로도 서는 q의 하한 최댓값 %.1f: q > %.1f, 곧 w >= %d" % (q0max, q0max, wmin))
    return tally, fails


def compare_counts(export_path, count_path):
    """내보내기의 CLASS 줄과 scripts/count_linear_closed_classes.g의 CLOSED 줄의 (|Y|, k, |N/Y|) 다중집합을 견준다."""
    import re
    a, b = [], []
    for line in open(export_path, encoding="utf-8"):
        mt = re.match(r"CLASS (\d+) \|Y\|=(\d+) k=(\d+) \|N/Y\|=(\d+) D=(\d+)", line)
        if mt:
            a.append((int(mt.group(2)), int(mt.group(3)), int(mt.group(4))))
    for line in open(count_path, encoding="utf-8"):
        mt = re.match(r"CLOSED (\d+) \|Y\|=(\d+) k=(\d+) \|N/Y\|=(\d+)", line)
        if mt:
            b.append((int(mt.group(2)), int(mt.group(3)), int(mt.group(4))))
    same = sorted(a) == sorted(b)
    print("견줌 %s (류 %d개) 대 %s (류 %d개): (|Y|, k, |N/Y|)의 다중집합이 %s" % (export_path, len(a), count_path, len(b), "같다" if same else "다르다"))
    return same


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("selftest")
    cmp_ = sub.add_parser("compare")
    cmp_.add_argument("export")
    cmp_.add_argument("count")
    r = sub.add_parser("run")
    r.add_argument("path")
    r.add_argument("m", type=int)
    r.add_argument("q", help="gen 또는 q = 2^w인 정수")
    r.add_argument("--only", default=None)
    r.add_argument("--dump", default=None)
    r.add_argument("--summary", action="store_true")
    r.add_argument("--digits", action="store_true", help="찾은 색칠(궤도 순서의 0/1/2 문자열)도 출력한다. 궤도 순서는 GAP이 고른 류 대표에 따라 실행마다 다를 수 있다")
    a = ap.parse_args()
    if a.cmd == "compare":
        sys.exit(0 if compare_counts(a.export, a.count) else 1)
    if a.cmd == "selftest":
        for (m, w) in [(2, 2), (2, 3), (3, 2), (3, 3), (2, 4), (3, 4)]:
            tot, bad = self_test(m, w)
            print("자체 점검 (m, w) = %s: 삼조 %d개, 불일치 %d개" % ((m, w), tot, bad))
            sys.stdout.flush()
    else:
        q = None if a.q == "gen" else int(a.q)
        only = [int(x) for x in a.only.split(",")] if a.only else None
        run(a.path, a.m, q, only=only, dump=a.dump, summary=a.summary, show_digits=a.digits)


if __name__ == "__main__":
    main()
