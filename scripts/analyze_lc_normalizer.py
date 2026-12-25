#!/usr/bin/env python3
r"""
analyze_lc_normalizer.py
========================
국소 덮개의 크기 lc(A, K) 를 정규화군 몫 N~ = N_Gamma(K)/K 쪽의 같은 양 lc_N 과 견준다.
(노트 3절 "일반 n (7)"의 명제 H 와 (6)의 국소 장애물. scripts/compare_c_distinguishing.py --save 가 만든 분할 자료를 읽는다.)

정의. K-궤도의 집합 O (k 개)와 Gamma 의 원소 gamma 마다 O 위의 분할 pi_gamma(변 {orb(x), orb(gamma x)} 로 이은 연결성분)가 있다.
가장 고운 것만 남긴 분할의 모임을 M_all (Gamma 의 모든 원소), M_N (N = N_Gamma(K) 의 원소만)이라 하자. 분할의 지지집합 supp = 크기 2 이상인 블록들의 합집합.
O 의 부분집합 Delta 에 대해 M(Delta) = {p : supp(p) <= Delta}.  2-색칠 chi: Delta -> {0,1} 이 분할 p 에 "고정된다"는 것은 chi 가 p 의 모든 블록에서
단색이라는 말이다(점 위 함수 g_chi 가 p 를 낸 gamma 에 고정된다는 것과 같다). 모든 chi 가 M(Delta) 의 어떤 분할에 고정되면 Delta 는 국소 덮개이다.
lc = 국소 덮개인 Delta 의 최소 크기, lc_N = 같은 것을 M_N 으로 한 값(없으면 '-': N~ 에 정칙 부분집합이 있어 N~ 쪽 조건만으로는 덮이지 않는다).
M_N <= M_all 이므로 lc <= lc_N. P 가 2-군이면 lc = lc_N (정규화군이 커지는 성질; 노트 명제 D(b), H). lc_N 은 N~ 의 "국소 장애물"의 크기(O 밖을 점마다 고정하는 N~ 의 원소들이
Delta 위에 하는 작용이 정칙 부분집합을 갖지 않는 최소 Delta)이다.

사용:  python3 -I scripts/analyze_lc_normalizer.py --parts 분할자료.jsonl.gz [--lc notes/analyze_local_cover_output.txt] [--show 5 7 9]
출력: 유형마다 L 줄, 끝에 요약.
  L m ci |A| kk |K| k [K-궤도 크기] 2군 D c lc lc_N |X_Delta| 분할수(lc)   (|X_Delta| = lc_N 의 Delta 에서 O 밖을 고정하는 N~ 의 원소 수는 계산하지 않고 '-')
2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import ast
import gzip
import json
import sys
from collections import Counter, defaultdict

from pysat.solvers import Cadical153


def support_mask(part):
    mk = 0
    for b in part:
        for o in b:
            mk |= 1 << o
    return mk


def two_colorable(parts_in_delta, delta_nodes):
    """Delta(노드 목록) 위에서, 모든 분할 p 에 대해 chi 가 p 의 어떤 블록에서 단색이 아닌 2-색칠이 있나(= p 마다 고정되지 않는 chi).
    있으면 그 Delta 에서는 덮이지 않는다(True)."""
    idx = {o: i + 1 for i, o in enumerate(delta_nodes)}   # 변수 i = 노드 o 의 색(참 = 1)
    clauses = []
    nv = len(delta_nodes)
    dvars = {}

    def dvar(a, b):
        nonlocal nv
        if (a, b) not in dvars:
            nv += 1
            v = nv
            dvars[(a, b)] = v
            xa, xb = idx[a], idx[b]
            # v => xa != xb
            clauses.append([-v, xa, xb])
            clauses.append([-v, -xa, -xb])
        return dvars[(a, b)]
    for p in parts_in_delta:
        lits = []
        for b in p:
            for t in range(len(b) - 1):
                lits.append(dvar(b[t], b[t + 1]))
        clauses.append(lits)
    if not delta_nodes:
        return False
    with Cadical153(bootstrap_with=clauses) as s:
        return s.solve()


def min_local_cover(k, parts):
    """parts: 분할(블록 리스트)의 목록. 국소 덮개인 Delta 의 최소 크기와 그때의 (Delta 마스크, 갇힌 분할 수). 없으면 (None, None, 0)."""
    sup = [support_mask(p) for p in parts]
    distinct = sorted(set(sup), key=lambda x: bin(x).count("1"))
    if not distinct:
        return None, None, 0
    tested = set()
    for cap in sorted({min(c, k) for c in (4, 6, 8, 12, 16, k)}):
        # 지지집합들의 합집합 가운데 크기 cap 이하인 것을 모두 모은다(한 번씩 확장)
        seen = {x for x in distinct if bin(x).count("1") <= cap}
        queue = list(seen)
        while queue:
            dm = queue.pop()
            for x in distinct:
                u = dm | x
                if u != dm and u not in seen and bin(u).count("1") <= cap:
                    seen.add(u)
                    queue.append(u)
        for dm in sorted(seen, key=lambda x: (bin(x).count("1"), x)):
            if dm in tested:
                continue
            tested.add(dm)
            inside = [p for p, x in zip(parts, sup) if (x & ~dm) == 0]
            if not inside:
                continue
            nodes = [o for o in range(k) if (dm >> o) & 1]
            if not two_colorable(inside, nodes):
                return bin(dm).count("1"), dm, len(inside)
    return None, None, 0


def parse_lc(path):
    out = []
    for line in open(path, encoding="utf-8"):
        if line.startswith("LC "):
            tk = line.split()
            m, ci, a, kk, ksz, k = (int(x) for x in tk[1:7])
            sizes = tuple(sorted(ast.literal_eval(tk[7])))
            out.append(((m, a, ksz, k, sizes), int(tk[8]), int(tk[9])))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", required=True)
    ap.add_argument("--lc")
    ap.add_argument("--show", nargs="*", type=int, default=[], help="이 lc 값을 가진 유형의 분할을 보인다")
    args = ap.parse_args()
    op = gzip.open if args.parts.endswith(".gz") else open
    types = [json.loads(line) for line in op(args.parts, "rt", encoding="utf-8")]
    types.sort(key=lambda t: (t["m"], t["A"], t["ci"], t["kk"]))
    rows = []
    for t in types:
        k = t["k"]
        lcA, dmA, nA = min_local_cover(k, t["minAll"])
        lcN, dmN, nN = min_local_cover(k, t["minNorm"])
        assert lcA is not None, ("안 나타나는 유형인데 국소 덮개가 없다", t["m"], t["ci"], t["kk"])
        rows.append(dict(t=t, lc=lcA, lcN=lcN, nA=nA, nN=nN, dmA=dmA, dmN=dmN))
        print("L", t["m"], t["ci"], t["A"], t["kk"], t["Ksz"], k, t["orbsz"], t["is2"], t["D"], t["c"], lcA, lcN if lcN else "-", nA, flush=True)
        if lcA in args.show:
            print("  M_all 의 분할(블록 리스트):", t["minAll"][:12], "…" if len(t["minAll"]) > 12 else "")
    bad = 0
    print("\n# ===== 요약")
    print("# 유형 수:", len(rows))
    c_lc = Counter(r["lc"] for r in rows)
    print("# lc 분포:", dict(sorted(c_lc.items())))
    two = [r for r in rows if r["t"]["is2"]]
    print("# 2-군 P 인 유형:", len(two), " lc != lc_N :", sum(1 for r in two if r["lc"] != r["lcN"]), "(0 이어야 한다)")
    if any(r["lc"] != r["lcN"] for r in two):
        bad += 1
    non2 = [r for r in rows if not r["t"]["is2"]]
    print("# 2-군이 아닌 P 인 유형:", len(non2))
    pair = Counter((r["lc"], r["lcN"]) for r in non2)
    print("# 2-군이 아닌 유형의 (lc, lc_N) 별 개수 ('None' = lc_N 없음):")
    for key in sorted(pair, key=lambda x: (x[0], x[1] or 99)):
        print("#   lc =", key[0], " lc_N =", key[1], " 개수", pair[key])
    print("# lc = lc_N 인 유형 수(2-군이 아닌 것 중):", sum(1 for r in non2 if r["lc"] == r["lcN"]),
          " lc < lc_N :", sum(1 for r in non2 if r["lcN"] and r["lc"] < r["lcN"]), " lc_N 없음 :", sum(1 for r in non2 if not r["lcN"]))
    if any(r["lcN"] and r["lc"] > r["lcN"] for r in rows):
        print("# 어긋남: lc > lc_N 인 유형이 있다")
        bad += 1
    if args.lc:
        old = Counter((key, lc, c) for key, lc, c in parse_lc(args.lc))
        ms = set(r["t"]["m"] for r in rows)
        old = Counter({k_: v for k_, v in old.items() if k_[0][0] in ms})
        new = Counter(((r["t"]["m"], r["t"]["A"], r["t"]["Ksz"], r["t"]["k"], tuple(sorted(r["t"]["orbsz"]))), r["lc"], r["t"]["c"]) for r in rows)
        same = old == new
        print("# 이전 LC 줄의 (m, |A|, |K|, k, 궤도 크기, lc, c) 다중집합과 같은가:", same, " (이전", sum(old.values()), "개, 이번", sum(new.values()), "개)")
        if not same:
            bad += 1
            for key in sorted(set(old) | set(new), key=str):
                if old[key] != new[key]:
                    print("#   다름", key, "이전", old[key], "이번", new[key])
    print("# 종료 코드", 1 if bad else 0)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
