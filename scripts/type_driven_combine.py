#!/usr/bin/env python3
"""
type_driven_combine.py
======================
`scripts/type_driven_absent.g` 의 출력(A, K, M 줄)을 읽어 n 별로 센다. 변수를 모두 쓰는 닫힌 군 H <= B_n 의 류는
"mu 의 GL(m,2)-궤도와 K 의 Gamma_mu-류의 쌍"과 일대일로 대응하므로(노트 `2026-11-12_stabilizer_types.md` 3절 "일반 n (5)"),
  (m, n) 에서 안 나타나는 변수를 모두 쓰는 류의 수 = Σ_{M 줄 (ci, n)}  nAbsent(ci),
  (m, n) 에서 변수를 모두 쓰는 닫힌 류의 수           = Σ_{M 줄 (ci, n)}  nClosed(ci)
이다. 이 값을 기존 표와 견준다.
  - 안 나타나는 류의 (m, n) 별 수: notes/analyze_absent_reduction_output.txt 의 "m 별" 줄 (n = 2..7).
  - K = 1 인 류: notes/check_translation_type_groups_output.txt 의 "m=M 안 나타남" 줄 (n = 2..9)과 순수 평행이동군 줄.
  - 닫힌 류 전체: notes/check_type_level_status_output.txt 의 (n, m, 상태) 개수 (n = 2..6; m <= 4 만 견준다).

사용: python3 -I scripts/type_driven_combine.py --m 4 --gap 출력.txt --mu mu_reps_m4.g [--nmax 9] [--types] [--notes notes]
      --gap 은 여러 번 줄 수 있다(같은 m 의 류를 나눠 돌린 출력을 합친다).

2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import os
import re
import sys
from collections import defaultdict


def parse_gap(paths):
    A = {}
    K = defaultdict(list)
    M = []
    for path in paths:
        with open(path, encoding="utf-8") as f:
            for line in f:
                if line.startswith("A "):
                    mt = re.match(r"A (\d+) (\d+) (\d+) \[(.*?)\] (\d+) (\d+) (\d+) (\d+) (\d+)", line)
                    ci, order, r, sizes, nN, nK, nCl, nAbs, nAbsC = mt.groups()
                    ci = int(ci)
                    rec = dict(order=int(order), r=int(r), sizes=tuple(int(x) for x in sizes.split(",")),
                               N=int(nN), nK=int(nK), nCl=int(nCl), nAbs=int(nAbs), nAbsC=int(nAbsC))
                    if ci in A and A[ci] != rec:
                        sys.exit("같은 류 번호 %d 의 A 줄이 서로 다름: 번호가 세션마다 다른 것 같다" % ci)
                    A[ci] = rec
                elif line.startswith("K "):
                    mt = re.match(r"K (\d+) (\d+) (\d+) (\d+) \[(.*?)\] (\d+) (\d+) (\d+)", line)
                    ci, kk, ordK, k, sizes, closed, absent, coarse = mt.groups()
                    K[int(ci)].append(dict(kk=int(kk), order=int(ordK), k=int(k), closed=int(closed), absent=int(absent)))
                elif line.startswith("M "):
                    mt = re.match(r"M (\d+) (\d+) (\d+) (\d+)", line)
                    ci, n, osz, idx = (int(x) for x in mt.groups())
                    M.append((ci, n, osz, idx))
    return A, K, M


def parse_mu_reps(path):
    reps = []
    with open(path, encoding="utf-8") as f:
        for line in f:
            mt = re.match(r"\[(\d+),(\d+),\[(.*)\]\],?$", line.strip())
            if mt:
                reps.append((int(mt.group(1)), int(mt.group(2)), tuple(int(x) for x in mt.group(3).split(","))))
    return reps


def parse_reduction_table(path):
    """analyze_absent_reduction_output.txt: n -> {m: 변수를 모두 쓰는 안 나타나는 류의 수}."""
    out = {}
    n = None
    with open(path, encoding="utf-8") as f:
        for line in f:
            mt = re.match(r"=== n=(\d+):", line)
            if mt:
                n = int(mt.group(1))
            mt = re.match(r"\s+m 별: \{(.*)\}", line)
            if mt and n is not None:
                out[n] = {int(a): int(b) for a, b in (kv.split(":") for kv in mt.group(1).split(","))}
    return out


def parse_translation_table(path):
    """check_translation_type_groups_output.txt: m -> {n: K = 1 안 나타남 수}, 그리고 순수 평행이동 줄."""
    res = defaultdict(dict)
    pure = {}
    ns = None
    with open(path, encoding="utf-8") as f:
        for line in f:
            mt = re.match(r"\s+n:\s+([\d ]+)$", line)
            if mt and ns is None:
                ns = [int(x) for x in mt.group(1).split()]
            mt = re.match(r"\s+m=(\d+) 안 나타남:\s+([\d ]+)$", line)
            if mt and ns:
                vals = [int(x) for x in mt.group(2).split()]
                res[int(mt.group(1))] = dict(zip(ns, vals))
            mt = re.match(r"\s+\(그 가운데 열이 서로 다른 것.*안 나타남:\s+([\d ]+)$", line)
            if mt and ns:
                pure = dict(zip(ns, [int(x) for x in mt.group(1).split()]))
    return res, pure


def parse_typelevel(path):
    """check_type_level_status_output.txt: (n, m, 상태) -> 개수."""
    out = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            mt = re.match(r"\s+n=(\d+) m=(\d+) (present|absent): (\d+)", line)
            if mt:
                out[(int(mt.group(1)), int(mt.group(2)), mt.group(3))] = int(mt.group(4))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--gap", action="append", required=True)
    ap.add_argument("--mu", required=True)
    ap.add_argument("--nmax", type=int, default=9)
    ap.add_argument("--types", action="store_true", help="닫힌 A 의 류마다 한 줄씩 낸다")
    ap.add_argument("--notes", default="notes")
    args = ap.parse_args()
    m = args.m

    A, K, M = parse_gap(args.gap)
    reps = parse_mu_reps(args.mu)
    print("m=%d: 닫힌 A 의 류 %d개, K 줄 %d개, M 줄 %d개 (mu 의 류 %d개)" % (m, len(A), sum(len(v) for v in K.values()), len(M), len(reps)))
    bad = 0
    if len(M) != len(reps):
        print("점검 실패: M 줄 수가 mu 의 류 수와 다르다 (모든 mu 가 정확히 한 닫힌 류에 속해야 한다)")
        bad += 1
    idxs = sorted(x[3] for x in M)
    if idxs != list(range(1, len(reps) + 1)):
        print("점검 실패: mu 대표 번호가 한 번씩 나오지 않는다")
        bad += 1
    for ci, n, osz, idx in M:
        if ci not in A:
            print("점검 실패: M 줄의 류 %d 가 A 줄에 없다" % ci)
            bad += 1
        if reps[idx - 1][0] != n or reps[idx - 1][1] != osz:
            print("점검 실패: M 줄과 mu 대표가 어긋남", ci, n, osz, idx)
            bad += 1
    # K = 1 은 류마다 정확히 하나이다
    for ci in A:
        k1 = [k for k in K[ci] if k["order"] == 1]
        if len(k1) != 1:
            print("점검 실패: 류 %d 에서 K = 1 인 줄이 %d개" % (ci, len(k1)))
            bad += 1
        if A[ci]["nK"] != len(K[ci]):
            print("점검 실패: 류 %d 의 nK 와 K 줄 수가 다름" % ci)
            bad += 1
        if A[ci]["nAbs"] != sum(k["absent"] for k in K[ci]) or A[ci]["nCl"] != sum(k["closed"] for k in K[ci]):
            print("점검 실패: 류 %d 의 A 줄 합계와 K 줄이 다름" % ci)
            bad += 1

    ns = list(range(2, args.nmax + 1))
    nmu = defaultdict(int)
    closed = defaultdict(int)
    absent = defaultdict(int)
    kone = defaultdict(int)
    kne1 = defaultdict(int)
    pure = defaultdict(int)
    first_n = {}
    spectrum = defaultdict(lambda: defaultdict(int))
    for ci, n, osz, idx in M:
        if n > args.nmax or ci not in A:
            continue
        nmu[n] += 1
        closed[n] += A[ci]["nCl"]
        absent[n] += A[ci]["nAbs"]
        k1abs = [k for k in K[ci] if k["order"] == 1][0]["absent"]
        kone[n] += k1abs
        kne1[n] += A[ci]["nAbs"] - k1abs
        if max(reps[idx - 1][2]) <= 1:
            pure[n] += k1abs
        spectrum[ci][n] += 1
        if ci not in first_n or n < first_n[ci]:
            first_n[ci] = n

    print("n               " + " ".join("%5d" % n for n in ns))
    print("mu 의 류        " + " ".join("%5d" % nmu[n] for n in ns))
    print("닫힌 류(본질적) " + " ".join("%5d" % closed[n] for n in ns))
    print("안 나타남(본질) " + " ".join("%5d" % absent[n] for n in ns))
    print("  그 가운데 K=1 " + " ".join("%5d" % kone[n] for n in ns))
    print("  그 가운데 K≠1 " + " ".join("%5d" % kne1[n] for n in ns))
    print("  순수 평행이동 " + " ".join("%5d" % pure[n] for n in ns))

    # 기존 표와 견주기
    red = os.path.join(args.notes, "analyze_absent_reduction_output.txt")
    if os.path.exists(red):
        tab = parse_reduction_table(red)
        ok = all(tab.get(n, {}).get(m, 0) == absent[n] for n in ns if n in tab)
        print("견줌 (analyze_absent_reduction_output: n = %d..%d 의 (m=%d) 안 나타나는 류 수): %s"
              % (min(tab), max(tab), m, "같다" if ok else "어긋남 " + str([(n, tab[n].get(m, 0), absent[n]) for n in ns if n in tab and tab[n].get(m, 0) != absent[n]])))
        if not ok:
            bad += 1
    trn = os.path.join(args.notes, "check_translation_type_groups_output.txt")
    if os.path.exists(trn):
        res, _pure_tab = parse_translation_table(trn)
        if m in res:
            ok = all(res[m].get(n, kone[n]) == kone[n] for n in ns)
            print("견줌 (check_translation_type_groups_output: K=1 안 나타남, m=%d, n = 2..9): %s" % (m, "같다" if ok else "어긋남"))
            if not ok:
                bad += 1
    typ = os.path.join(args.notes, "check_type_level_status_output.txt")
    if os.path.exists(typ):
        tl = parse_typelevel(typ)
        okc = True
        for n in range(2, 7):
            if n > args.nmax:
                continue
            want = tl.get((n, m, "present"), 0) + tl.get((n, m, "absent"), 0)
            if want != closed[n]:
                okc = False
                print("  닫힌 류(본질) 어긋남: n=%d 표 %d, 이 열거 %d" % (n, want, closed[n]))
        print("견줌 (check_type_level_status_output: 변수를 모두 쓰는 닫힌 류 수, m=%d, n = 2..6): %s" % (m, "같다" if okc else "어긋남"))
        if not okc:
            bad += 1
        oka = True
        for n in range(2, 7):
            if n > args.nmax:
                continue
            if tl.get((n, m, "absent"), 0) != absent[n]:
                oka = False
                print("  안 나타남 어긋남: n=%d 표 %d, 이 열거 %d" % (n, tl.get((n, m, "absent"), 0), absent[n]))
        print("견줌 (같은 파일: 안 나타나는 류 수): %s" % ("같다" if oka else "어긋남"))
        if not oka:
            bad += 1

    if args.types:
        print("\n닫힌 A 의 류 (ci, |A|, r = A 의 0 아닌 벡터 위 궤도 수, 궤도 크기, |N_GL(A)|, nK, 닫힌 K, 안 나타나는 K(Γ-류), 합친 류, n <= %d 에서 mu 의 류 수의 n-분포)" % args.nmax)
        for ci in sorted(A):
            a = A[ci]
            sp = dict(sorted(spectrum[ci].items()))
            print("  ci=%-3d |A|=%-5d r=%-2d %-34s |N|=%-5d nK=%-4d 닫힘=%-4d 안나타남=%-3d 합친=%-3d 첫 n=%s  %s"
                  % (ci, a["order"], a["r"], str(list(a["sizes"])), a["N"], a["nK"], a["nCl"], a["nAbs"], a["nAbsC"],
                     first_n.get(ci, "-"), sp))
    print("점검 어긋남 %d개" % bad)


if __name__ == "__main__":
    main()
