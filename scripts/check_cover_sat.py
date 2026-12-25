#!/usr/bin/env python3
r"""
check_cover_sat.py
==================
`scripts/export_cover_data.g` 가 낸 C 줄(닫힌 K 마다 가장 고운 병합 분할들)을 읽어 K 마다 "나타남 / 안 나타남"을
SAT 풀이기(pysat, Glucose4)로 다시 가리고, 같은 A 의 `scripts/type_driven_absent.g` 출력(A, K 줄)과 견준다.

배경(노트 `2026-11-12_stabilizer_types.md` 3절 "일반 n (5)", 정리 E). K <= Gamma = V x| A (K ∩ V = 1) 의 K-궤도가 k 개이고
K 밖의 Gamma 의 원소 gamma 마다 "궤도 orb(x) 와 orb(gamma x) 를 이은" 연결성분 분할 P_gamma 를 만들었다. K-불변 2-색칠 c : {1..k} -> {0,1}
을 gamma 가 고정하면 c 는 P_gamma 의 블록마다 상수이다. 그러므로
    K 가 나타난다  <=>  어떤 색칠 c 가 남긴 분할 P 마다 "어떤 i 에서 c(i) != c(P 에서 i 의 대표)" 를 만족한다.
이것은 SAT 이다. 변수 c_1..c_k 와, 분할 P 의 대표가 i 가 아닌 점 i 마다 보조 변수 d_{P,i} (d_{P,i} -> c_i != c_{root(i)}) 를 두고,
분할 P 마다 절 (OR_i d_{P,i}) 를 둔다. 풀리면 나타나고(모형 c 는 파이썬이 따로 점검한다) 안 풀리면 안 나타난다
(k <= --brute-max-k 이면 모든 색칠을 직접 훑어 다시 확인한다).
닫힘은 "이산수 = 0"(K 밖의 Gamma 의 원소 가운데 모든 K-궤도를 제자리에 두는 것이 없음)과 GAP 의 ClosedInGroup 이 같은지로 점검한다.

사용:
  python3 -I scripts/check_cover_sat.py --export 내보낸파일.txt[.gz] [--export 더.txt] [--gap type_driven_absent_출력.txt ...] [--brute-max-k 20] [--propf-m 5]
  --gap 을 주면 같은 번호 ci 의 A 줄 (nK, 닫힌 K 수, 안 나타나는 K 수)과 K 줄의 다중집합 (|K|, k, 궤도 크기, 닫힘, 안 나타남)을 견준다.
  (류 번호 ci 와 kk 는 세션마다 다를 수 있어, A 를 (위수, 궤도 크기, K 의 수)로 알아보고 K 는 다중집합으로 견준다. 닫힌 K 의 분할을 만들지 않은 줄(skip)이 있는 A 는
   안 나타남 쪽을 견주지 않는다. 닫히지 않은 K 의 skip 줄은 안 나타남이 아니므로 견줄 수 있다: 2026-12-25 이후의 내보내기는 닫히지 않은 K 만 건너뛴다.)
  --propf-m M : 안 나타나는 K 가운데 노트 명제 F 의 꼴(위수 2^(M-2), 궤도 4개, 모두 길이 2^(M-2))의 수를 센다.

2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import gzip
import re
import sys
from collections import Counter, defaultdict

import numpy as np
from pysat.solvers import Glucose4


def parse_export(paths):
    """C 줄들을 읽는다. '# EXPORT ci=.. |A|=.. sizes=[..]' 머리줄마다 블록 하나(같은 A 의 K 들)를 만든다.
    GAP 이 긴 줄을 80열 등에서 갈라 놓을 수 있어(분할이 수백 개인 K 의 줄) 파일 전체의 줄바꿈을 공백으로 바꾼 뒤 읽는다."""
    blocks = []
    tok = re.compile(r"# EXPORT ci=(\d+) \|A\|=(\d+) sizes=\[([\d, ]*)\]"
                     r"|C +(\d+) +(\d+) +(\d+) +(\d+) +\[([\d, ]*)\] +(\d) +(?:(skip)|(\d+) +(\d+))")
    for path in paths:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8") as f:
            text = f.read().replace("\r", " ").replace("\n", " ")
        ms = list(tok.finditer(text))
        cur = None
        for idx, m in enumerate(ms):
            if m.group(1) is not None:
                cur = dict(ci=int(m.group(1)), order=int(m.group(2)),
                           sizes=tuple(int(x) for x in m.group(3).replace(" ", "").split(",") if x != ""), rows=[], path=path)
                blocks.append(cur)
                continue
            if cur is None:
                sys.exit("C 줄 앞에 '# EXPORT' 머리줄이 없음: " + path)
            ci, kk, ordK, k, sizes, closed = m.group(4), m.group(5), m.group(6), m.group(7), m.group(8), m.group(9)
            row = dict(ci=int(ci), kk=int(kk), ordK=int(ordK), k=int(k),
                       sizes=tuple(int(x) for x in sizes.replace(" ", "").split(",") if x != ""),
                       closed=int(closed), skip=(m.group(10) is not None))
            if not row["skip"]:
                row["nDiscrete"] = int(m.group(11))
                nparts = int(m.group(12))
                seg_end = ms[idx + 1].start() if idx + 1 < len(ms) else len(text)
                seg = text[m.end():seg_end]
                parts = [[int(x) for x in p.replace(" ", "").split(",")] for p in re.findall(r"\[([\d, ]*)\]", seg)]
                if len(parts) != nparts:
                    sys.exit("분할 수가 맞지 않음 (ci=%s kk=%s: %d != %d)" % (ci, kk, len(parts), nparts))
                for p in parts:
                    if len(p) != row["k"]:
                        sys.exit("분할 길이가 k 와 다름 (ci=%s kk=%s)" % (ci, kk))
                row["parts"] = parts
            cur["rows"].append(row)
    return blocks


def parse_gap(paths):
    """type_driven_absent.g 출력의 A 줄마다 기록 하나를 만든다 (이어지는 K 줄은 같은 번호의 A 줄에 붙인다)."""
    recs = []
    for path in paths:
        cur = None
        with open(path, encoding="utf-8") as f:
            for line in f:
                if line.startswith("A "):
                    mt = re.match(r"A (\d+) (\d+) (\d+) \[(.*?)\] (\d+) (\d+) (\d+) (\d+) (\d+)", line)
                    ci, order, r, sizes, nN, nK, nCl, nAbs, nAbsC = mt.groups()
                    cur = dict(ci=int(ci), order=int(order), sizes=tuple(int(x) for x in sizes.replace(" ", "").split(",") if x != ""),
                               nK=int(nK), nCl=int(nCl), nAbs=int(nAbs), K=[])
                    recs.append(cur)
                elif line.startswith("K "):
                    mt = re.match(r"K (\d+) (\d+) (\d+) (\d+) \[(.*?)\] (\d+) (\d+) (\d+)", line)
                    ci, kk, ordK, k, sizes, closed, absent, coarse = mt.groups()
                    if cur is None or cur["ci"] != int(ci):
                        sys.exit("K 줄이 A 줄 뒤에 이어지지 않음: " + line[:100])
                    cur["K"].append((int(ordK), int(k), tuple(int(x) for x in sizes.replace(" ", "").split(",") if x != ""),
                                     int(closed), int(absent)))
    return recs


def solve_cover(k, parts):
    """색칠 c in {0,1}^k 가운데 모든 분할 P 에서 어떤 i 의 c_i != c_P(i) 인 것이 있나. (있으면 모형 c, 없으면 None)"""
    nvar = k
    clauses = []
    for p in parts:
        big = []
        for i in range(1, k + 1):
            r = p[i - 1]
            if r == i:
                continue
            nvar += 1
            d = nvar
            clauses.append([-d, i, r])
            clauses.append([-d, -i, -r])
            big.append(d)
        clauses.append(big)          # 대표가 모두 자기 자신인 분할(이산)이면 빈 절 -> 풀리지 않음 (닫힌 K 에서는 생기지 않는다)
    s = Glucose4(bootstrap_with=clauses)
    ok = s.solve()
    model = s.get_model() if ok else None
    s.delete()
    if not ok:
        return None
    return [1 if model[i] > 0 else 0 for i in range(k)]


def covered_by_partitions(c, parts):
    """색칠 c 가 어떤 분할의 블록마다 상수인가 (참이면 어떤 gamma 가 고정한다)."""
    for p in parts:
        if all(c[i] == c[p[i] - 1] for i in range(len(c))):
            return True
    return False


def brute_absent(k, parts):
    """모든 2^k 색칠이 어떤 분할의 블록마다 상수이면 참 (안 나타남)."""
    n = 1 << k
    idx = np.arange(n, dtype=np.int64)
    C = ((idx[:, None] >> np.arange(k, dtype=np.int64)[None, :]) & 1).astype(np.uint8)
    cov = np.zeros(n, dtype=bool)
    for p in parts:
        cols = np.array(p, dtype=np.int64) - 1
        cov |= (C == C[:, cols]).all(axis=1)
        if cov.all():
            return True
    return bool(cov.all())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", action="append", required=True)
    ap.add_argument("--gap", action="append", default=[])
    ap.add_argument("--brute-max-k", type=int, default=20)
    ap.add_argument("--propf-m", type=int, default=0)
    args = ap.parse_args()

    blocks = parse_export(args.export)
    rows = [r for b in blocks for r in b["rows"]]
    print("읽은 A %d개, K 줄 %d개 (분할 없이 건너뜀 %d개)" % (len(blocks), len(rows), sum(1 for r in rows if r["skip"])))
    bad = []
    nbrute = 0
    for b in blocks:
        for r in b["rows"]:
            r["absent"] = None
            if r["skip"]:
                if not r["closed"]:
                    r["absent"] = 0      # 닫히지 않은 K 는 분할 없이도 안 나타남이 아니다
                continue
            closed_py = 1 if r["nDiscrete"] == 0 else 0
            if closed_py != r["closed"]:
                bad.append(("닫힘 불일치", b["ci"], r["kk"]))
            if not closed_py:
                r["absent"] = 0
                continue
            c = solve_cover(r["k"], r["parts"])
            if c is not None:
                if covered_by_partitions(c, r["parts"]):
                    bad.append(("모형이 덮임", b["ci"], r["kk"]))
                r["absent"] = 0
            else:
                r["absent"] = 1
                if r["k"] <= args.brute_max_k:
                    nbrute += 1
                    if not brute_absent(r["k"], r["parts"]):
                        bad.append(("전수 훑기와 불일치", b["ci"], r["kk"]))
    print("전수 훑기로 다시 확인한 안 나타남: %d개 (k <= %d)" % (nbrute, args.brute_max_k))

    tot = Counter()
    for b in blocks:
        rs = b["rows"]
        nK = len(rs)
        nCl = sum(1 for r in rs if r["closed"])
        nAbs = sum(1 for r in rs if r["absent"] == 1)
        nSkip = sum(1 for r in rs if r["skip"])
        nSkipClosed = sum(1 for r in rs if r["skip"] and r["closed"])
        b["nK"], b["nCl"], b["nAbs"], b["skip"] = nK, nCl, nAbs, nSkipClosed > 0     # skip = 닫힌 K 를 건너뛴 A
        tot["nK"] += nK; tot["nCl"] += nCl; tot["nAbs"] += nAbs; tot["skipClosed"] += nSkipClosed
        print("  ci=%-4d |A|=%-6d nK=%-5d 닫힌 K=%-5d 안 나타나는 K=%-5d%s" % (b["ci"], b["order"], nK, nCl, nAbs, ("  (건너뜀 %d)" % nSkip) if nSkip else ""))
    print("합계: K %d개, 닫힌 %d개, 안 나타남 %d개" % (tot["nK"], tot["nCl"], tot["nAbs"]))
    if tot["skipClosed"]:
        print("분할 없이 건너뛴 줄 가운데 닫힌 K: %d개 (이 줄들은 안 나타남을 판정하지 못했다)" % tot["skipClosed"])

    if args.gap:
        recs = parse_gap(args.gap)
        index = defaultdict(list)
        for g in recs:
            index[(g["order"], g["sizes"], g["nK"])].append(g)
        nmatched = 0
        gap_bad = []
        for b in blocks:
            cand = index.get((b["order"], b["sizes"], b["nK"]), [])
            if not cand:
                print("  (|A|=%d, 궤도 %s, nK=%d: 견줄 GAP 출력이 없음)" % (b["order"], list(b["sizes"]), b["nK"]))
                gap_bad.append((b["ci"], "견줄 GAP 줄이 없음"))
                continue
            rs = b["rows"]
            okany = False
            for g in cand:
                ok_counts = (g["nCl"] == b["nCl"] and (b["skip"] or g["nAbs"] == b["nAbs"]))
                mine = Counter((r["ordK"], r["k"], r["sizes"], r["closed"]) for r in rs)
                theirs = Counter((a, bb, c, d) for (a, bb, c, d, e) in g["K"])
                ok_shape = (mine == theirs)
                ok_abs = True
                if not b["skip"]:
                    ok_abs = (Counter((r["ordK"], r["k"], r["sizes"], r["closed"], r["absent"]) for r in rs) == Counter(g["K"]))
                if ok_counts and ok_shape and ok_abs:
                    okany = True
                    break
            if okany:
                nmatched += 1
            else:
                gap_bad.append((b["ci"], "A 줄/모양/안 나타남 불일치"))
        print("GAP 출력과 견줌: %d개 A 가운데 %d개가 같다" % (len(blocks), nmatched))
        bad += [("GAP 출력과 불일치",) + x for x in gap_bad]

    shapes = Counter((r["ordK"], r["k"], r["sizes"]) for r in rows if r["absent"] == 1)
    print("안 나타나는 K 의 모양 (|K|, k, 궤도 크기): 개수")
    for key in sorted(shapes):
        print("  %s: %d" % (key, shapes[key]))
    if args.propf_m:
        q = 1 << (args.propf_m - 2)
        cnt = sum(v for (o, kk, s), v in shapes.items() if o == q and kk == 4 and s == (q,) * 4)
        print("명제 F 의 꼴(|K| = %d, 궤도 4개, 모두 길이 %d)인 안 나타나는 K: %d개 / 안 나타나는 K 전체 %d개" % (q, q, cnt, sum(shapes.values())))
    print("점검 어긋남 %d개" % len(bad))
    for b in bad[:20]:
        print("  ", b)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
