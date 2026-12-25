#!/usr/bin/env python3
r"""
test_single_new_color.py
========================
노트 3절 "일반 n (7)"의 $c \le D + 1$ 관찰(m <= 4에서 c - D in {0, 1})의 이유를 찾는 시험.

가설. c = D + 1 인 유형에서, D 개의 색으로 모든 조건을 채우지는 못하지만 "D 색 + 새 색 하나를 K-궤도 하나(o*)에만 칠하는" 색칠은 언제나 있다.
동기. 점 위 함수 g 가 K-불변이고 H >= K 가 g 를 고정하면 g 는 H-궤도 위에서 상수이다. K-궤도 o* 를 새 색 하나로 칠하면 o* 를 포함하는 H-궤도가 o* 보다 큰 H 는
모두 g 를 고정하지 못한다(그 궤도 안에 새 색과 다른 색이 함께 있다). 그래서 o* 를 H-궤도로 갖는 H 만 나머지 색칠이 막으면 된다.

계산. scripts/compare_c_distinguishing.py --save 가 만든 분할 자료(notes/compare_c_distinguishing_parts.jsonl.gz)에서 c = D + 1 인 유형마다
 (1) 가장 고운 분할 minAll(Gamma 의 모든 원소)을 모두 채우는 (D+1)-색칠 가운데 마지막 색을 쓰는 궤도 수가 가장 적은 것의 궤도 수 t_min (SAT, CaDiCaL),
 (2) t_min = 1 이면 새 색을 칠할 수 있는 궤도 o* 의 크기들을 센다.
--dump 로 덤프를 함께 주면 찾은 색칠(t_min 의 색칠과 새 색을 받을 수 있는 궤도마다의 색칠)을 점 위 함수 g 로 만들어 Gamma 전체에서 g o gamma = g 인 gamma 의 수가 |K| 인지
정의 그대로 세어 확인한다(분할과 독립인 점검). 덤프를 주지 않으면 분할 쪽 조건만 쓴 SAT 결과이다.

사용:  python3 -I scripts/test_single_new_color.py --parts notes/compare_c_distinguishing_parts.jsonl.gz [--dump notes/dump_absent_types_output.txt.gz]
출력: 유형마다 S 줄 (m |A| |K| k [K-궤도 크기] D c t_min [새 색을 받을 수 있는 궤도의 크기들]), 끝에 요약.
2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import gzip
import importlib.util
import json
import os
import sys
from collections import Counter

import numpy as np

from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical153


def solve(k, parts, r, last_max, force_orbit=None):
    """chi: O -> {0..r-1} 이 모든 분할의 어떤 블록에서 상수가 아니고, 색 r-1 을 받는 궤도가 last_max 개 이하인 것이 있는가.
    force_orbit 가 정해지면 그 궤도가 색 r-1 을 받아야 한다. 있으면 (chi), 없으면 None."""
    nv = 0

    def new():
        nonlocal nv
        nv += 1
        return nv
    x = [[new() for _ in range(r)] for _ in range(k)]
    clauses = []
    for o in range(k):
        clauses.append([x[o][c] for c in range(r)])
        for c1 in range(r):
            for c2 in range(c1 + 1, r):
                clauses.append([-x[o][c1], -x[o][c2]])
    d = {}

    def dv(a, b):
        if (a, b) not in d:
            v = new()
            d[(a, b)] = v
            for c in range(r):
                clauses.append([-v, -x[a][c], -x[b][c]])
        return d[(a, b)]
    for p in parts:
        lits = []
        for b in p:
            for t in range(len(b) - 1):
                lits.append(dv(b[t], b[t + 1]))
        if not lits:
            return None
        clauses.append(lits)
    last = [x[o][r - 1] for o in range(k)]
    if last_max < k:
        card = CardEnc.atmost(lits=last, bound=last_max, top_id=nv, encoding=EncType.seqcounter)
        clauses.extend(card.clauses)
    if force_orbit is not None:
        clauses.append([x[force_orbit][r - 1]])
    # 색 0..r-2 의 이름 바꿈 대칭을 깨기 위해 첫 궤도(새 색을 받지 않는다면)의 색을 0 으로 둔다
    if force_orbit != 0:
        clauses.append([x[0][0], x[0][r - 1]])
    with Cadical153(bootstrap_with=clauses) as s:
        if not s.solve():
            return None
        model = set(l for l in s.get_model() if l > 0)
    chi = []
    for o in range(k):
        cs = [c for c in range(r) if x[o][c] in model]
        assert len(cs) == 1
        chi.append(cs[0])
    return chi


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(os.path.dirname(os.path.abspath(__file__)), name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def build_points(t, cmpm):
    """덤프의 유형 t 에서 Gamma 의 원소(행렬 E)와 K-궤도 표지 lab(분할 자료와 같은 궤도 번호)을 만든다."""
    n = 2 ** t["m"]
    E = cmpm.closure([[v - 1 for v in g] for g in t["ggens"]], n)
    Kel = cmpm.closure([[v - 1 for v in g] for g in t["kgens"]], n)
    assert E.shape[0] == n * t["A"] and Kel.shape[0] == t["Ksz"]
    rep = Kel.min(axis=0)
    reps = sorted(set(int(v) for v in rep))
    idx = {r: i for i, r in enumerate(reps)}
    lab = np.array([idx[int(rep[x])] for x in range(n)], dtype=np.int64)
    return E.astype(np.int64), lab


def stab_count(E, lab, chi):
    g = np.array([chi[o] for o in lab], dtype=np.int64)
    return int((g[E] == g[None, :]).all(axis=1).sum())


def check(chi, parts):
    """chi 가 모든 분할의 어떤 블록에서 상수가 아님을 직접 확인한다."""
    for p in parts:
        if not any(len(set(chi[o] for o in b)) > 1 for b in p):
            return False
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", required=True)
    ap.add_argument("--dump", nargs="+", help="덤프를 주면 찾은 색칠을 점 위 함수로 만들어 정의 그대로 확인한다")
    args = ap.parse_args()
    recs = []
    with gzip.open(args.parts, "rt") as f:
        for line in f:
            recs.append(json.loads(line))
    dumpt = None
    if args.dump:
        cmpm = _load("compare_c_distinguishing")
        dumpt = {(t["m"], t["ci"], t["A"], t["kk"]): t for t in cmpm.read_dump(args.dump)}
    n_def = 0
    tally = Counter()
    sizes_tally = Counter()
    n_gap = 0
    for rec in recs:
        D, c, k = rec["D"], rec["c"], rec["k"]
        if c != D + 1:
            continue
        parts = rec["minAll"]
        assert solve(k, parts, D, k) is None, "c = D + 1 인데 D 색으로 된다"
        if dumpt is not None:
            E, lab = build_points(dumpt[(rec["m"], rec["ci"], rec["A"], rec["kk"])], cmpm)
            assert sorted(int((lab == i).sum()) for i in range(k)) == sorted(rec["orbsz"])
            assert [int((lab == i).sum()) for i in range(k)] == rec["orbsz"], "궤도 번호가 분할 자료와 다르다"
        tmin = None
        for t in range(1, k + 1):
            chi = solve(k, parts, D + 1, t)
            if chi is not None:
                assert check(chi, parts)
                assert sum(1 for v in chi if v == D) <= t
                if dumpt is not None:
                    assert stab_count(E, lab, chi) == rec["Ksz"], "정의 그대로 센 안정화군의 위수가 |K| 가 아니다"
                    n_def += 1
                tmin = t
                break
        assert tmin is not None
        ok_sizes = []
        if tmin == 1:
            for o in range(k):
                chi = solve(k, parts, D + 1, 1, force_orbit=o)
                if chi is not None:
                    assert check(chi, parts) and sum(1 for v in chi if v == D) == 1
                    if dumpt is not None:
                        assert stab_count(E, lab, chi) == rec["Ksz"], "정의 그대로 센 안정화군의 위수가 |K| 가 아니다"
                        n_def += 1
                    ok_sizes.append(rec["orbsz"][o])
        else:
            n_gap += 1
        tally[(D, c, tmin)] += 1
        for s in set(ok_sizes):
            sizes_tally[s] += 1
        print("S", rec["m"], rec["A"], rec["Ksz"], k, rec["orbsz"], D, c, tmin, sorted(Counter(ok_sizes).items()))
    print("요약: (D, c, t_min)별 유형 수:", dict(sorted(tally.items())))
    print("t_min >= 2 인 유형 수:", n_gap)
    print("새 색을 받을 수 있는 궤도의 크기별 유형 수(한 유형에서 한 번씩):", dict(sorted(sizes_tally.items())))
    if dumpt is not None:
        print("정의 그대로(점 위 함수, Gamma 전체) 확인한 색칠 수:", n_def, "(모두 안정화군의 위수 = |K|)")


if __name__ == "__main__":
    sys.exit(main())
