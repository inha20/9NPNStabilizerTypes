#!/usr/bin/env python3
r"""
check_dump_by_definition.py
===========================
scripts/dump_absent_types.g 의 덤프("T ..." 줄)에 적힌 유형 (A, K) 마다, 분할도 SAT 도 쓰지 않고 정의 그대로 두 가지를 다시 센다.
  (a) 닫힘: K-궤도마다 서로 다른 값을 준 함수 g 의 안정화군(Gamma = V x| A 안에서)의 위수가 |K| 이다.
      (K-불변인 함수의 안정화군은 K 를 포함하고, K-궤도를 하나씩 고정하는 군과 같다. 이 위수가 |K| 이면 K 는 닫혔다.)
  (b) 안 나타남: K-궤도의 모든 2-색칠 chi (점 위 함수 g = chi o 궤도번호)의 안정화군의 위수가 |K| 보다 크다.
      (색의 바꿈으로 같은 것은 한 번만 센다: 첫 번째 궤도의 색을 0 으로 고정한다.)
이 두 점검은 GAP 의 ClosedInGroup, CoverAbsent 의 판정을 독립으로 다시 확인하는 것이다. 덤프에 적히지 않은 유형(빠진 유형)은 잡지 못한다.

사용:  python3 -I scripts/check_dump_by_definition.py --dump notes/dump_m5_sample_output.txt.gz [--max-work 4e9] [--only-m M]
   일의 양 2^(k-1) * |Gamma| * 2^m 이 --max-work 를 넘는 유형은 건너뛰고 세어 알린다(기본 4e9).
출력: 유형마다 D 줄  D m ci |A| kk |K| k |Gamma| 닫힘위수 최소2색안정화군위수 결과(ok / 건너뜀 / 어긋남)  와 끝의 요약. 어긋남이 있으면 종료 코드 1.
2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import importlib.util
import os
import sys
import time

import numpy as np


def _load(name):
    spec = importlib.util.spec_from_file_location(
        name, os.path.join(os.path.dirname(os.path.abspath(__file__)), name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", nargs="+", required=True)
    ap.add_argument("--max-work", type=float, default=4e9)
    ap.add_argument("--only-m", type=int)
    args = ap.parse_args()
    cmpm = _load("compare_c_distinguishing")
    types = cmpm.read_dump(args.dump)
    if args.only_m is not None:
        types = [t for t in types if t["m"] == args.only_m]
    n_ok = n_skip = n_bad = 0
    t0 = time.time()
    for t in types:
        n2 = 2 ** t["m"]
        E = cmpm.closure([[v - 1 for v in g] for g in t["ggens"]], n2)
        Kel = cmpm.closure([[v - 1 for v in g] for g in t["kgens"]], n2)
        assert E.shape[0] == n2 * t["A"] and Kel.shape[0] == t["Ksz"], "군의 위수가 덤프와 다르다"
        rep = Kel.min(axis=0)
        reps = sorted(set(int(v) for v in rep))
        idx = {r: i for i, r in enumerate(reps)}
        lab = np.array([idx[int(rep[x])] for x in range(n2)], dtype=np.int64)
        k = len(reps)
        assert k == t["k"] and sorted(int((lab == i).sum()) for i in range(k)) == list(t["sizes"])
        base = (t["m"], t["ci"], t["A"], t["kk"], t["Ksz"], k, E.shape[0])
        work = (2.0 ** (k - 1)) * E.shape[0] * n2
        if work > args.max_work:
            n_skip += 1
            print("D", *base, "-", "-", "건너뜀(일이 너무 크다)")
            continue
        Ei = E.astype(np.int64)
        g = lab.astype(np.int64)
        closed_ord = int((g[Ei] == g[None, :]).all(axis=1).sum())
        best = None
        for bits in range(2 ** (k - 1)):                  # 첫 번째 궤도의 색은 0
            chi = np.zeros(k, dtype=np.int64)
            for o in range(1, k):
                chi[o] = (bits >> (o - 1)) & 1
            g = chi[lab]
            cnt = int((g[Ei] == g[None, :]).all(axis=1).sum())
            if best is None or cnt < best:
                best = cnt
        ok = (closed_ord == t["Ksz"]) and (best > t["Ksz"])
        n_ok += ok
        n_bad += (not ok)
        print("D", *base, closed_ord, best, "ok" if ok else "어긋남")
    print("# 요약: 유형 %d개, 정의 그대로 확인한 것 %d개(모두 닫혔고 안 나타난다), 건너뜀 %d개, 어긋남 %d개, %.0f초" % (
        len(types), n_ok, n_skip, n_bad, time.time() - t0))
    sys.exit(1 if n_bad else 0)


if __name__ == "__main__":
    main()
