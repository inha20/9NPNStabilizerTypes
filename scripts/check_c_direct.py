#!/usr/bin/env python3
r"""
check_c_direct.py
=================
`scripts/export_cover_dump.g` 가 (DUMP_DIRECT := true 로) 낸 Y 줄, 곧 닫힌 K 마다 분할을 쓰지 않고 군론으로 직접 구한 "필요한 값의 수 c"를
`scripts/analyze_local_cover.py` 의 출력(LC 줄: 가장 고운 분할에서 SAT 와 전수로 구한 c)과 견준다.
두 계산은 입력부터 다르다. 직접 쪽은 Gamma = P = F_2^m x| A 와 K 만 쓴다: K-궤도의 색칠 chi(색은 0 .. c-1)마다 점 위의 함수 g 의 Gamma-안정화군(GAP 의 Stabilizer)이
K 인지 정의 그대로 보고, 가장 작은 c 를 찾는다(c-1 색 이하의 색칠을 모두 훑어 없음을 확인했는지는 Y 줄의 '하한전수' 칸이다). 분할 쪽은 가장 고운 병합 분할을 쓴다.

견주는 것(류 번호 ci 는 세션마다 달라질 수 있어 쓰지 않고, 각 m 안에서 |A| 가 같은 류들을 한 묶음으로 본다):
  (가) 묶음마다 Y 줄의 수가 내보내기 파일의 닫힌 K 의 수와 같다.
  (나) 묶음마다 Y 줄의 c >= 3 인 K 들의 (|K|, k, K-궤도 크기, c) 다중집합이 LC 줄(안 나타나는 유형)의 같은 다중집합과 같다. (c = 2 는 나타나는 K 이다.)
  (다) 직접 쪽의 하한전수 칸이 모두 1 이다(c-1 색 이하를 모두 훑어 없음을 확인).
  (라) 직접 쪽에서 c 를 찾지 못한 K 가 없다.

사용:  python3 -I scripts/check_c_direct.py --analysis notes/analyze_local_cover_output.txt --direct notes/c_direct_data.txt.gz --export notes/cover_export_m2.txt.gz notes/cover_export_m3.txt.gz notes/cover_export_m4.txt.gz
  --direct 파일은 export_cover_dump.g 의 출력에서 '# DUMP' 줄과 'Y ' 줄만 남긴 것이다(gzip 도 된다). 어긋나면 종료 코드 1.

2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import gzip
import re
import sys
from collections import Counter, defaultdict


def opener(path):
    return gzip.open if path.endswith(".gz") else open


def parse_direct(paths):
    """{(m, |A|): [(|K|, k, 크기, c 또는 None, 하한전수)]}  (류 번호 ci 는 쓰지 않는다)."""
    out = defaultdict(list)
    for path in paths:
        cur = None
        with opener(path)(path, "rt", encoding="utf-8") as f:
            txt = f.read().replace("\\\n", "")
        for line in txt.split("\n"):
            mt = re.match(r"# DUMP m=(\d+) ci=(\d+) \|A\|=(\d+) sizes=\[([\d, ]*)\]", line)
            if mt:
                cur = (int(mt.group(1)), int(mt.group(2)), int(mt.group(3)))
                continue
            mt = re.match(r"Y (\d+) (\d+) (\d+) (\d+) \[([\d, ]*)\] (\d+|fail) (\d) (\d+) chi=", line)
            if mt:
                ci, kk, ordK, k, sizes, c, low, vis = mt.groups()
                if cur is None or int(ci) != cur[1]:
                    sys.exit("Y 줄이 자기 '# DUMP' 머리줄 밖에 있음: " + line[:80])
                sizes = tuple(int(x) for x in sizes.replace(" ", "").split(",") if x)
                out[(cur[0], cur[2])].append((int(ordK), int(k), sizes, None if c == "fail" else int(c), int(low)))
    return out


def parse_analysis(path):
    """LC 줄 -> {(m, |A|): [(|K|, k, 크기, c)]}."""
    out = defaultdict(list)
    with open(path, encoding="utf-8") as f:
        for line in f:
            if not line.startswith("LC "):
                continue
            t = line.split()
            m, order, ordK, k = int(t[1]), int(t[3]), int(t[5]), int(t[6])
            sizes = tuple(int(x) for x in t[7].strip("[]").split(",") if x)
            c = int(t[9]) if t[9].isdigit() else None
            out[(m, order)].append((ordK, k, sizes, c))
    return out


def closed_counts(paths):
    """내보내기 파일들 -> {(m, |A|): 닫힌 K 의 수}."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("alc", __file__.rsplit("/", 1)[0] + "/analyze_local_cover.py")
    alc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(alc)
    out = Counter()
    for p in paths:
        m, blocks = alc.parse_export(p)
        for b in blocks:
            out[(m, b["order"])] += sum(1 for r in b["rows"] if r["closed"])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", required=True)
    ap.add_argument("--direct", nargs="+", required=True)
    ap.add_argument("--export", nargs="+", required=True)
    a = ap.parse_args()
    direct = parse_direct(a.direct)
    ana = parse_analysis(a.analysis)
    closed = closed_counts(a.export)
    bad = []
    per_m = defaultdict(lambda: Counter())
    cdist = defaultdict(Counter)
    keys = sorted(set(direct) | set(closed))
    for key in keys:
        m, order = key
        ys = direct.get(key, [])
        per_m[m]["|A| 묶음"] += 1
        per_m[m]["닫힌 K (직접 쪽 Y 줄)"] += len(ys)
        if len(ys) != closed.get(key, 0):
            bad.append("m=%d |A|=%d: 닫힌 K 의 수가 다름 (내보내기 %d, 직접 %d)" % (m, order, closed.get(key, 0), len(ys)))
        d_abs = Counter((o, k, s, c) for (o, k, s, c, low) in ys if c is None or c >= 3)
        a_abs = Counter(ana.get(key, []))
        if d_abs != a_abs:
            bad.append("m=%d |A|=%d: 안 나타나는 유형의 (|K|, k, 크기, c) 다중집합이 다름: 직접에만 %s, 분할 쪽에만 %s" % (
                m, order, dict(d_abs - a_abs), dict(a_abs - d_abs)))
        for (o, k, s, c, low) in ys:
            cdist[m][c] += 1
            if c is None:
                bad.append("m=%d |A|=%d |K|=%d k=%d: c 를 찾지 못함" % (m, order, o, k))
            if not low:
                per_m[m]["하한을 전수로 확인하지 못한 K"] += 1
                bad.append("m=%d |A|=%d |K|=%d k=%d c=%s: c-1 색 이하를 모두 훑지 못함" % (m, order, o, k, c))
    extra = sorted(set(ana) - set(direct))
    if extra:
        bad.append("직접 점검이 없는 (m, |A|) 묶음(분할 쪽에는 안 나타나는 유형이 있음): %s" % extra)
    for m in sorted(per_m):
        print("m=%d: |A| 묶음 %d개, 닫힌 K %d개(직접 점검), 직접 구한 c 의 분포 %s, 분할 쪽 안 나타나는 유형 %d개" % (
            m, per_m[m]["|A| 묶음"], per_m[m]["닫힌 K (직접 쪽 Y 줄)"],
            dict(sorted(cdist[m].items(), key=lambda kv: (kv[0] is None, kv[0] or 0))),
            sum(len(v) for kk, v in ana.items() if kk[0] == m)))
    print("합계: 직접 구한 c >= 3 인 K %d개가 분할 쪽의 안 나타나는 유형 %d개와 (|K|, k, K-궤도 크기, c) 다중집합이 |A| 묶음마다 같은지 견줌" % (
        sum(1 for m in cdist for c, n in cdist[m].items() if c is None or c >= 3 for _ in range(n)), sum(len(v) for v in ana.values())))
    print("점검 어긋남 %d개" % len(bad))
    for b in bad[:20]:
        print("  ", b)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
