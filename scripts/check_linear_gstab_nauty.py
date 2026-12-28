#!/usr/bin/env python3
# scripts/check_linear_gstab_nauty.py (Claude가 쓴 코드이고 저자 검토 전이다)
#
# 텐서 꼴 H = Y (x) GL(W) <= G = GL(b,2)(b = m w <= 10)의 G 안 값을 pynauty로 정확히 센다(노트 3절 (23)의 (15)). GAP의 집합 안정자군 계산은 b = 10(점 1023개)에서 한 번에 몇 분씩 걸려 쓰지 못했다.
# 방법: 점 p(V = F_2^b의 0 아닌 벡터, 색칠 chi의 색을 준다)와 함수 f(V*의 0 아닌 원소, 한 색)를 f(p) = 1일 때 잇는 이분 그래프를 만든다. 두 부분(점, 함수)을 지키는 그래프의 자기동형군은
#   PG(b-1,2)의 점-초평면 결합 구조의 상관 없는 자기동형군, 곧(사영 기하의 기본정리) GL(b,2) 안에서 색칠을 지키는 원소의 군이다. 그래서 |Aut|가 |Stab_G(chi)|이다(정확한 값; 근삿값이 아니다).
#   |H| = |Y| |GL(w,2)|이다. 모든 궤도에 다른 색을 준 색칠의 안정자군도 H이어야 한다(H가 닫혔다는 말이고 각 류의 첫 줄이 이를 확인한다).
# 입력: scripts/export_linear_classes_orbits.g의 출력(MCAP = min(m, w)로 내보낸 파일)과 아래 부명령의 옵션.
# 부명령:
#   exact  <내보낸 파일> <m> <w> --ids 류,류,... [--cert 증명서 출력] [--maxd 4] [--trials 300]
#          류마다 c_lin을 센다. 색 수 d = 2, 3, ...를 차례로 시험한다. 2색(k <= 14)과 3색(k <= 10)은 모든 색칠(색 번호를 처음 나온 순서로 바꾼 것)을 훑고 그 밖은 무작위 색칠 trials개이다.
#          --cert는 scripts/check_linear_direct_cert.py --dump-colour의 출력이고 그 류의 증명서 색칠을 해당 색 수에서 먼저 시험한다. |Stab_G(chi)| = |H|인 색칠이 처음 나온 d에서
#          이전 d가 모두 전수였으면 "c_lin = d", 아니면 "c_lin <= d"라고 적는다.
#   pairs  <내보낸 파일> <m> <w> --ids 류,류,...
#          쌍 병합 S_ab(궤도 a, b만 한 덩어리로 묶고 나머지는 궤도마다 다른 색)의 |S_ab|/|H|, 병합 그래프(|S_ab| > |H|인 쌍이 변)의 이분 여부와 삼각형.
#   verify <내보낸 파일> <m> <w> --cert 증명서 출력
#          증명서 출력의 색칠 모두의 |Stab_G(chi)|가 |H|인지 센다(보조정리 CT와 코드의 독립 점검).
#   selftest   (인자 없음) 모든 점을 한 색으로 칠한 그래프의 자기동형군 위수가 |GL(b,2)|인지 b = 6, 8, 10에서 센다.
#   norm   <내보낸 파일> <m> <w> --xlevel X 수준 출력 [--ids 류,...]
#          N_G(H)(= 궤도 분할의 안정자군; 점, 함수, 궤도 정점의 그래프)의 위수를 N_T(H)의 위수와 견주고 N_G(H)/H가 k개 궤도에 일으키는 군의 구별수 D_lin을 센다(군의 위수가 5000을 넘으면 None).
#          X 수준 출력은 scripts/check_linear_m5_xlevel.g의 "X5 류" 줄(MCAP = min(m, w))이고 |N_T/H| = |N/Y|, D_T를 거기서 읽는다.
#          D_lin 뒤의 별표는 작은 색 수의 배제가 무작위 탐색에 기댄다는 표시이다(D_lin의 상계).
# 쓰는 법: python3 -I scripts/check_linear_gstab_nauty.py exact exp_5_2.txt 5 2 --ids 212,1248,464 --cert cert_5_2.txt   (pynauty가 필요하다: pip install pynauty)
import argparse
import ast
import itertools
import math
import os
import re
import sys

import numpy as np
import pynauty

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_linear_direct_cert import parse, build_V  # noqa: E402


def build_adj(b):
    N = (1 << b) - 1
    p = np.arange(1, N + 1, dtype=np.int64)
    x = p[:, None] & p[None, :]
    x ^= x >> 32
    x ^= x >> 16
    x ^= x >> 8
    x ^= x >> 4
    x ^= x >> 2
    x ^= x >> 1
    par = (x & 1).astype(bool)
    adj = {}
    for i in range(N):
        adj[i] = [N + int(j) for j in np.nonzero(par[i])[0]]
    return N, adj


class GStab:
    def __init__(self, b):
        self.b = b
        self.N, self.adj = build_adj(b)
        self.g = pynauty.Graph(2 * self.N, directed=False, adjacency_dict=self.adj)

    def order(self, pointcolour):
        N = self.N
        classes = {}
        for i in range(N):
            classes.setdefault(int(pointcolour[i]), set()).add(i)
        vc = [classes[c] for c in sorted(classes)] + [set(range(N, 2 * N))]
        self.g.set_vertex_coloring(vc)
        gens, g1, g2, orbs, no = pynauty.autgrp(self.g)
        return g1 * 10 ** g2


def zorder(w):
    return math.prod(2 ** w - 2 ** i for i in range(w))


def setup(args):
    vec, subs, classes, glorder = parse(args.export)
    n, sid, first = build_V(vec, subs, args.m, args.w)
    byidx = {c["idx"]: c for c in classes}
    return vec, subs, classes, glorder, n, sid, byidx


def point_labels(cls, nsub, sid):
    osub = np.full(nsub, -1, dtype=np.int64)
    for i, o in enumerate(cls["orbs"]):
        for s in o:
            osub[s - 1] = i
    return osub, osub[sid[1:]]


def read_cert(fn):
    out = {}
    for line in open(fn, encoding="utf-8"):
        mt = re.match(r"CERT 류 (\d+) \|Y\|=(\d+) k=(\d+) 증명서: (\S+).*색칠=(\[.*\])", line)
        if mt:
            out[int(mt.group(1))] = (mt.group(4), np.array(ast.literal_eval(mt.group(5))))
    return out


def rgs(k, d):
    """정확히 d개의 색을 쓰는 색칠 가운데 색 번호가 처음 나타나는 순서인 것(제한 성장 문자열)을 모두 낸다."""
    def rec(prefix, used):
        pos = len(prefix)
        if k - pos < d - used:
            return
        if pos == k:
            yield tuple(prefix)
            return
        for c in range(min(used + 1, d)):
            prefix.append(c)
            yield from rec(prefix, max(used, c + 1))
            prefix.pop()
    yield from rec([], 0)


def cmd_exact(a):
    vec, subs, classes, glorder, n, sid, byidx = setup(a)
    ids = [int(x) for x in a.ids.split(",")]
    cert = read_cert(a.cert) if a.cert else {}
    GS = GStab(a.m * a.w)
    zord = zorder(a.w)
    nsub = len(subs)
    for ci in ids:
        cls = byidx[ci]
        k = cls["k"]
        rng = np.random.default_rng([7, ci])
        osub, lab = point_labels(cls, nsub, sid)
        sizes = np.bincount(lab, minlength=k)
        Hord = cls["ordY"] * zord
        print("EX 류 %d |Y|=%d k=%d |H|=%d 궤도크기=%s" % (ci, cls["ordY"], k, Hord, sorted(sizes.tolist())), flush=True)
        val = GS.order(lab)
        print("EX   궤도마다 다른 색: |Stab|=%d (|H|=%d) %s" % (round(val), Hord, "닫힘" if abs(val - Hord) < 0.5 else "닫히지 않음!"), flush=True)
        ccol = cert[ci][1] if ci in cert else None
        ncert = len(set(ccol.tolist())) if ccol is not None else None
        prev_exh = True
        for d in range(2, a.maxd + 1):
            exhaustive = (d == 2 and k <= 14) or (d == 3 and k <= 10)
            good = []
            tot = 0
            if ccol is not None and ncert == d:
                tot += 1
                v = GS.order(ccol[lab])
                print("EX   %d색 증명서 색칠: |Stab|/|H| = %.6g" % (d, v / Hord), flush=True)
                if abs(v - Hord) < 0.5:
                    good.append(list(map(int, ccol)))
                    if prev_exh:
                        print("EX   => c_lin = %d (이전 색 수는 모두 전수로 배제, 증명서 색칠이 좋다)" % d, flush=True)
                        break
            if exhaustive:
                cand = (np.array(c) for c in rgs(k, d))
            else:
                cand = (rng.integers(0, d, size=k) for _ in range(a.trials))
            for colour in cand:
                if len(set(colour.tolist())) < d:
                    continue
                tot += 1
                v = GS.order(colour[lab])
                if abs(v - Hord) < 0.5:
                    good.append(list(map(int, colour)))
            print("EX   %d색 %s: 시험 %d개 가운데 |Stab| = |H|인 색칠 %d개%s" % (d, "전수" if exhaustive else "무작위", tot, len(good), (" 예: %s" % good[0]) if good else ""), flush=True)
            if good:
                print("EX   => c_lin %s %d%s" % ("=" if prev_exh else "<=", d, "" if prev_exh else " (이전 색 수의 배제가 무작위 탐색이라 상계이다)"), flush=True)
                break
            if not exhaustive:
                prev_exh = False
        else:
            print("EX   => %d색까지 좋은 색칠을 찾지 못했다" % a.maxd, flush=True)


def cmd_pairs(a):
    vec, subs, classes, glorder, n, sid, byidx = setup(a)
    ids = [int(x) for x in a.ids.split(",")]
    GS = GStab(a.m * a.w)
    zord = zorder(a.w)
    nsub = len(subs)
    for ci in ids:
        cls = byidx[ci]
        k = cls["k"]
        osub, lab = point_labels(cls, nsub, sid)
        sizes = np.bincount(lab, minlength=k)
        Hord = cls["ordY"] * zord
        print("PR 류 %d |Y|=%d k=%d |H|=%d 궤도크기=%s" % (ci, cls["ordY"], k, Hord, sizes.tolist()), flush=True)
        edges = []
        ratio = {}
        for x, y in itertools.combinations(range(k), 2):
            colour = np.arange(k)
            colour[y] = x
            r = GS.order(colour[lab]) / Hord
            ratio[(x + 1, y + 1)] = r
            if r > 1.0000001:
                edges.append((x + 1, y + 1))
        print("PR   병합 그래프의 변 %d개: %s" % (len(edges), [(e, round(ratio[e], 3)) for e in edges]), flush=True)
        adj = {i: set() for i in range(1, k + 1)}
        for x, y in edges:
            adj[x].add(y)
            adj[y].add(x)
        col = {}
        bip = True
        for s0 in range(1, k + 1):
            if s0 in col:
                continue
            col[s0] = 1
            q = [s0]
            while q:
                u = q.pop()
                for v in adj[u]:
                    if v not in col:
                        col[v] = 3 - col[u]
                        q.append(v)
                    elif col[v] == col[u]:
                        bip = False
        tri = [t for t in itertools.combinations(range(1, k + 1), 3) if t[1] in adj[t[0]] and t[2] in adj[t[0]] and t[2] in adj[t[1]]]
        print("PR   이분 그래프인가: %s, 삼각형 %s" % (bip, tri), flush=True)


def cmd_verify(a):
    vec, subs, classes, glorder, n, sid, byidx = setup(a)
    cert = read_cert(a.cert)
    GS = GStab(a.m * a.w)
    zord = zorder(a.w)
    nsub = len(subs)
    eq = gt = lt = 0
    bad = []
    for ci in sorted(cert):
        kind, colour = cert[ci]
        cls = byidx[ci]
        osub, lab = point_labels(cls, nsub, sid)
        val = GS.order(colour[lab])
        Hord = cls["ordY"] * zord
        if abs(val - Hord) < 0.5:
            eq += 1
        elif val > Hord:
            gt += 1
            bad.append((ci, kind, val / Hord))
        else:
            lt += 1
            bad.append((ci, kind, "작음", val, Hord))
    print("VERIFY b=%d: 증명서 색칠 %d개 가운데 |Stab| = |H| %d개, 더 큰 것 %d개, 작은 것 %d개" % (a.m * a.w, eq + gt + lt, eq, gt, lt))
    print("VERIFY 어긋난 류:", bad[:20])


def cmd_norm(a):
    vec, subs, classes, glorder, n, sid, byidx = setup(a)
    nh = {}
    for l in open(a.xlevel, encoding="utf-8"):
        mt = re.match(r"X5 류 (\d+) \|Y\|=(\d+) k=(\d+) \|N/Y\|=(\d+) D=(\d+)", l)
        if mt:
            nh[int(mt.group(1))] = (int(mt.group(2)), int(mt.group(4)), int(mt.group(5)))
    only = set(int(x) for x in a.ids.split(",")) if a.ids else None
    GS = GStab(a.m * a.w)
    N = GS.N
    zord = zorder(a.w)
    nsub = len(subs)
    eq = diff = 0
    dist = {}
    for cls in classes:
        ci = cls["idx"]
        if only is not None and ci not in only:
            continue
        if ci not in nh:
            continue
        k = cls["k"]
        osub, lab = point_labels(cls, nsub, sid)
        sizes = np.bincount(lab, minlength=k)
        adj = {i: list(GS.adj[i]) for i in range(N)}
        for i in range(k):
            adj[2 * N + i] = [int(p) for p in np.nonzero(lab == i)[0]]
        vc = [set(range(N)), set(range(N, 2 * N))]
        bysize = {}
        for i in range(k):
            bysize.setdefault(int(sizes[i]), set()).add(2 * N + i)
        vc += [bysize[s] for s in sorted(bysize)]
        g = pynauty.Graph(2 * N + k, directed=False, adjacency_dict=adj, vertex_coloring=vc)
        gens, g1, g2, orbs, no = pynauty.autgrp(g)
        val = g1 * 10 ** g2
        ny, ntq, dt = nh[ci][0], nh[ci][1], nh[ci][2]
        ratio = round(val / (cls["ordY"] * zord))
        if ratio == ntq:
            eq += 1
        else:
            diff += 1
        perms = [tuple(int(gg[2 * N + i]) - 2 * N for i in range(k)) for gg in gens]
        ident = tuple(range(k))
        grp = {ident}
        frontier = [ident]
        while frontier and len(grp) <= 5000:
            new = []
            for x in frontier:
                for pm in perms:
                    y = tuple(pm[x[i]] for i in range(k))
                    if y not in grp:
                        grp.add(y)
                        new.append(y)
            frontier = new
        qord = len(grp)
        Dl = None
        rnd = False
        if qord <= 5000:
            els = [g_ for g_ in grp if g_ != ident]

            def trivial_stab(col):
                for g_ in els:
                    if all(col[g_[i]] == col[i] for i in range(k)):
                        return False
                return True

            if qord == 1:
                Dl = 1
            else:
                rng2 = np.random.default_rng([3, ci])
                for d in range(2, k + 1):
                    found = False
                    if d ** k <= 400000:
                        for col in itertools.product(range(d), repeat=k):
                            if len(set(col)) == d and trivial_stab(col):
                                found = True
                                break
                    else:
                        for _ in range(20000):
                            if trivial_stab(rng2.integers(0, d, size=k).tolist()):
                                found = True
                                break
                        if not found:
                            rnd = True
                    if found:
                        Dl = d
                        break
        key = (Dl, rnd)
        dist[key] = dist.get(key, 0) + 1
        note = "" if qord == ratio or qord > 5000 else "(군의 위수 %d: 불일치)" % qord
        print("NORM 류 %d |Y|=%d k=%d |N_G/H|=%d |N_T/H|=%d D_T=%d D_lin=%s%s %s" % (ci, cls["ordY"], k, ratio, ntq, dt, Dl, "*" if (Dl is not None and rnd) else "", note), flush=True)
    print("NORM b=%d: 류 %d개 가운데 |N_G(H)| = |N_T(H)| %d개, 다른 것 %d개" % (a.m * a.w, eq + diff, eq, diff))
    print("NORM (D_lin, 별표)의 분포:", sorted(dist.items(), key=lambda t: (t[0][0] is None, t[0][0] or 0, t[0][1])))


def cmd_selftest(a):
    """모든 점을 한 색으로 칠하면 안정자군은 G = GL(b,2) 전체여야 한다."""
    for b in (6, 8, 10):
        GS = GStab(b)
        v = GS.order(np.zeros(GS.N, dtype=int))
        gl = math.prod(2 ** b - 2 ** i for i in range(b))
        rel = abs(v - gl) / gl
        print("SELFTEST b=%d |Aut|=%.15g |GL(%d,2)|=%d 상대 오차 %.1e %s" % (b, v, b, gl, rel, "일치" if rel < 1e-9 else "불일치!"), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("selftest")
    for name in ("exact", "pairs", "verify", "norm"):
        sp = sub.add_parser(name)
        sp.add_argument("export")
        sp.add_argument("m", type=int)
        sp.add_argument("w", type=int)
        if name in ("exact", "pairs", "norm"):
            sp.add_argument("--ids", default=None, required=(name != "norm"))
        if name == "exact":
            sp.add_argument("--cert", default=None)
            sp.add_argument("--maxd", type=int, default=4)
            sp.add_argument("--trials", type=int, default=300)
        if name == "verify":
            sp.add_argument("--cert", required=True)
        if name == "norm":
            sp.add_argument("--xlevel", required=True)
    a = ap.parse_args()
    {"exact": cmd_exact, "pairs": cmd_pairs, "verify": cmd_verify, "norm": cmd_norm, "selftest": cmd_selftest}[a.cmd](a)


if __name__ == "__main__":
    main()
