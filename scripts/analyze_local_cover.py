#!/usr/bin/env python3
r"""
analyze_local_cover.py
======================
`scripts/export_cover_data.g` 가 낸 덮개 자료(닫힌 K 마다 가장 고운 병합 분할들)에서 안 나타나는 유형마다
"국소 덮개"의 최소 크기 lc 를 구한다. 노트 3절 "일반 n (7)"의 명제 H(국소 덮개)와 명제 I(필요한 값의 수)의 계산이다. (6)의 D_8-블록을 일반화한 것이다.

배경. 닫힌 유형 (A, K) 의 K-궤도가 k 개이고(그 집합을 O 라 하자) K 밖의 원소 gamma 마다 O 위의 분할 P_gamma 가 있다
(`export_cover_data.g` 머리말). K-불변 2-색칠은 O 의 부분집합 S 이고 S 가 gamma 로 고정된다는 것은
S 가 P_gamma 의 블록들의 합집합이라는 말이다. 정리 E(b): K 가 안 나타난다 <=> O 의 모든 부분집합이 어떤 P_gamma 의 블록들의 합집합이다.

국소 덮개. O 의 부분집합 Delta 에 대해, O - Delta 위에서 모든 점이 외톨이 블록인 분할(지지집합 supp(P) = 크기 2 이상인 블록들의 합집합이
Delta 안에 있는 분할) 만 모아 F(Delta) 라 하자. F(Delta) 의 분할들이 Delta 의 모든 부분집합을 덮으면(모든 S <= Delta 가 F(Delta) 의 어떤 분할의
블록들의 합집합이면) O 의 모든 부분집합도 덮인다(S 의 Delta 밖 부분은 외톨이 블록들의 합집합이기 때문이다). 그러므로 국소 덮개가 있으면 K 는 안 나타난다.
lc = 국소 덮개를 이루는 Delta 의 최소 크기. lc <= k 이고 lc = k 이면 "더 줄일 수 없다"(전역).
(가장 고운 분할만 남긴 자료로 충분하다: 거친 분할 P 를 고운 분할 P' 가 대신하면 supp(P') 는 supp(P) 안에 있고 덮는 부분집합은 늘어난다.)
예: D_8-블록은 |Delta| = 4, S_3-블록(Delta 의 세 점 위의 대칭군)은 |Delta| = 3.
Delta 의 최소성에서 Delta 는 어떤 분할들의 지지집합의 합집합이므로 그런 Delta 만 훑는다.

출력(줄 형식): LC m ci |A| kk |K| k [K-궤도 크기] lc c 분할수 모양
  ci 는 A 의 류 번호, kk 는 K 의 류 번호(GAP 세션마다 바뀔 수 있는 표시용 번호), lc = 국소 덮개의 최소 크기, c = 필요한 값의 수(아래).
  분할수 = 최소 Delta 에 갇힌 분할의 수(lc = k 이면 가장 고운 분할 전체의 수), 모양 = 그 분할들의 블록 크기(쌍 하나뿐이면 2x1 꼴).
  lc = 크기 tmax(기본 8) 이하의 국소 덮개가 없으면 '>8' 이다(k > tmax 인 유형만).
  분할 모양 = Delta 에 갇힌 분할들의 블록 크기 목록(내림차순)을 모은 다중집합.
그리고 m 별 SUMLC 줄(lc 의 분포), 분할 없이 내보낸 줄(skip)의 수를 쓴다.

사용:  python3 -I scripts/analyze_local_cover.py --tmax 16 [--gap notes/type_driven_absent_gap_output_m2.txt ...] \
           notes/cover_export_m2.txt.gz notes/cover_export_m3.txt.gz notes/cover_export_m4.txt.gz
(m 은 파일 머리의 '# m=..' 줄에서 읽는다.) 세 파일을 모두 합쳐 몇 초 걸린다. --tmax 는 국소 덮개로 시험할 Delta 의 최대 크기이고, k 의 최댓값(16) 이상이면 전수이다.
--gap 은 같은 m 의 type_driven_absent.g 출력이다. 덮개 자료에 분할 없이 내보낸 줄(skip)이 있으면 그 줄들의 안 나타남 개수를 GAP 출력에서 빼서
SKIPABS 줄로 모양만 쓴다(국소 덮개는 계산하지 않았다). 지금의 `notes/cover_export_m4.txt.gz` 에는 skip 줄이 닫히지 않은 K(안 나타남 판정에 쓰이지 않는다)뿐이라
SKIPABS 는 0 이다. 2026-12-25 이전의 내보내기에는 닫힌 K 33개도 skip 이어서 이 줄에 모양만 적혔고 lc 와 c 는 없었다.
끝에 요약(SUM... 줄)을 쓴다: m 별 lc 의 분포, 더 줄일 수 없는 유형(lc = k)의 묶음(IRR 줄), 필요한 값의 수 c 의 분포(C 줄).

필요한 값의 수 c. K-불변 함수 g: F_2^m -> {0, ..., c-1} 가운데 Stab_P(g) = K 인 것이 있는 가장 작은 c(c = 2 이면 나타남). g 는 O 의 색칠 chi 이고
Stab_P(g) = K 라는 것은 모든 (가장 고운) 분할에서 chi 가 단색이 아닌 블록이 하나는 있다는 말이다. 정리 E 의 증명은 값의 개수를 쓰지 않으므로
c 는 B_n 안에서 이 유형의 군을 안정화군으로 갖는 함수가 가져야 하는 값의 최소 개수이다. python-sat(pysat)이 있으면 SAT 로 구하고 증명서와 전수로 점검한다
(c 개 색으로 되는 색칠은 분할마다 직접 확인하고, c - 1 개로 안 된다는 판정은 (c-1)^k 가 3,000,000 이하이면 전수로, 그보다 크면 다른 풀이기로 다시 한다).
pysat 이 없으면 c 는 '?' 로 쓴다.

쌍 병합 그래프와의 점검(SUMODD 줄). 가장 고운 분할 가운데 정확히 한 쌍만 합치는 분할(쌍 병합)을 변으로 하는 O 위의 그래프를 M 이라 하자(노트 3절의 병합 그래프 판정법).
M 의 홀수 순환 a_1, ..., a_(2j+1) 이 있으면 Delta = {a_1, ..., a_(2j+1)} 위의 쌍 병합들이 Delta 의 모든 부분집합을 덮는다(홀수 순환의 2-색칠에는 단색 변이 있다).
그러므로 lc <= (M 의 가장 짧은 홀수 순환의 길이), 특히 M 에 삼각형이 있으면 lc = 3 이고, lc = 3 이면(덮개가 세 쌍 병합뿐이므로) M 에 삼각형이 있다.
이 스크립트는 안 나타나는 유형마다 두 말이 맞는지 단언하고(어긋나면 '내부 오류'로 멈춘다) 개수를 센다.

2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다. parse_export 는 `check_cover_sat.py` 의 것과 같다.
"""
import argparse
import gzip
import itertools
import re
import sys
import time
from collections import Counter, defaultdict

import numpy as np

try:
    from pysat.solvers import Cadical153, Glucose4
    HAVE_SAT = True
except ImportError:  # pragma: no cover
    HAVE_SAT = False


def parse_export(path):
    """check_cover_sat.py 의 parse_export 와 같다. (m, 블록 목록) 을 낸다."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        text = f.read().replace("\r", " ").replace("\n", " ")
    mm = re.search(r"# m=(\d+)", text)
    m = int(mm.group(1)) if mm else None
    tok = re.compile(r"# EXPORT ci=(\d+) \|A\|=(\d+) sizes=\[([\d, ]*)\]"
                     r"|C +(\d+) +(\d+) +(\d+) +(\d+) +\[([\d, ]*)\] +(\d) +(?:(skip)|(\d+) +(\d+))")
    ms = list(tok.finditer(text))
    blocks, cur = [], None
    for idx, t in enumerate(ms):
        if t.group(1) is not None:
            cur = dict(ci=int(t.group(1)), order=int(t.group(2)), rows=[])
            blocks.append(cur)
            continue
        if cur is None:
            sys.exit("C 줄 앞에 '# EXPORT' 머리줄이 없음")
        ci, kk, ordK, k, sizes, closed = t.group(4), t.group(5), t.group(6), t.group(7), t.group(8), t.group(9)
        row = dict(ci=int(ci), kk=int(kk), ordK=int(ordK), k=int(k),
                   sizes=tuple(int(x) for x in sizes.replace(" ", "").split(",") if x != ""),
                   closed=int(closed), skip=(t.group(10) is not None))
        if not row["skip"]:
            row["nDiscrete"] = int(t.group(11))
            nparts = int(t.group(12))
            seg_end = ms[idx + 1].start() if idx + 1 < len(ms) else len(text)
            seg = text[t.end():seg_end]
            parts = [[int(x) for x in p.replace(" ", "").split(",")] for p in re.findall(r"\[([\d, ]*)\]", seg)]
            if len(parts) != nparts:
                sys.exit("분할 수가 맞지 않음 (ci=%s kk=%s)" % (ci, kk))
            row["parts"] = parts
        cur["rows"].append(row)
    return m, blocks


def blocks_of(p):
    """대표 목록(1-기준; 연결성분의 가장 작은 번호) -> 블록 비트마스크 목록."""
    d = {}
    for i, r in enumerate(p):
        d[r] = d.get(r, 0) | (1 << i)
    return list(d.values())


def popcount(x):
    return bin(x).count("1")


def union_array(blocks, k, S):
    """길이 2^k 의 불리언 배열: S 가 블록들의 합집합이면 참."""
    ok = np.ones(1 << k, dtype=bool)
    for b in blocks:
        if b & (b - 1) == 0:
            continue
        x = S & b
        ok &= (x == 0) | (x == b)
    return ok


def analyze_row(k, parts, tmax):
    """(absent, lc, 분할수, 최소 Delta 의 모양) 을 낸다. lc = None 이면 tmax 이하의 국소 덮개 없음."""
    S = np.arange(1 << k, dtype=np.int32)
    bl = [blocks_of(p) for p in parts]
    U = [union_array(b, k, S) for b in bl]
    cov = np.zeros(1 << k, dtype=bool)
    for u in U:
        cov |= u
    if not cov.all():
        return False, None, len(parts), None
    supports = []
    for b in bl:
        s = 0
        for x in b:
            if x & (x - 1):
                s |= x
        supports.append(s)
    uniq = sorted(set(supports), key=lambda s: (popcount(s), s))
    # Delta 후보: 지지집합들의 합집합 가운데 크기가 tmax 이하인 것
    cands = {s for s in uniq if popcount(s) <= tmax}
    frontier = set(cands)
    while frontier:
        new = set()
        for d in frontier:
            for s in uniq:
                u = d | s
                if u not in cands and popcount(u) <= tmax:
                    new.add(u)
        cands |= new
        frontier = new
    order = sorted(cands, key=lambda d: (popcount(d), d))
    for D in order:
        t = popcount(D)
        F = [i for i, s in enumerate(supports) if s & ~D == 0]
        if not F:
            continue
        pos = [i for i in range(k) if D >> i & 1]
        j = np.arange(1 << t, dtype=np.int32)
        sub = np.zeros(1 << t, dtype=np.int32)
        for idx, p in enumerate(pos):
            sub |= ((j >> idx) & 1) << p
        c = np.zeros(1 << t, dtype=bool)
        for i in F:
            c |= U[i][sub]
            if c.all():
                break
        if c.all():
            shape = Counter()
            for i in F:
                sizes = tuple(sorted((popcount(x) for x in bl[i] if x & ~D == 0 and (x & (x - 1))), reverse=True))
                shape[sizes] += 1
            return True, t, len(F), shape
    return True, None, len(parts), None


def block_lists(p):
    """대표 목록 -> 크기 2 이상인 블록들(궤도 번호 목록)."""
    d = defaultdict(list)
    for i, r in enumerate(p):
        d[r].append(i)
    return [b for b in d.values() if len(b) > 1]


def odd_girth(k, parts):
    """쌍 병합(정확히 한 쌍만 합치는 분할)을 변으로 하는 O 위의 그래프 M 의 가장 짧은 홀수 순환의 길이. 이분 그래프이면 None."""
    adj = [set() for _ in range(k)]
    for p in parts:
        bl = block_lists(p)
        if len(bl) == 1 and len(bl[0]) == 2:
            a, b = bl[0]
            adj[a].add(b)
            adj[b].add(a)
    best = None
    for s0 in range(k):
        dist = {(s0, 0): 0}
        queue = [(s0, 0)]
        for (v, par) in queue:
            for w in adj[v]:
                st = (w, 1 - par)
                if st not in dist:
                    dist[st] = dist[(v, par)] + 1
                    queue.append(st)
        if (s0, 1) in dist and (best is None or dist[(s0, 1)] < best):
            best = dist[(s0, 1)]
    return best


def solve_colors(k, parts, c, solver=None):
    """모든 분할에서 단색이 아닌 블록이 있는 c-색칠 chi: O -> [c] 를 SAT 로 찾는다. 없으면 None."""
    solver = solver or Cadical153
    s = solver()
    var = lambda o, col: 1 + o * c + col
    nv = k * c
    for o in range(k):
        s.add_clause([var(o, col) for col in range(c)])
        for a in range(c):
            for b in range(a + 1, c):
                s.add_clause([-var(o, a), -var(o, b)])
    s.add_clause([var(0, 0)])            # 색의 이름을 바꾸는 대칭을 한 번 깬다
    for p in parts:
        ys = []
        for b in block_lists(p):
            nv += 1
            y = nv
            ys.append(y)
            for col in range(c):          # y 이면 블록 b 는 색 col 하나로만 이루어지지 않는다
                s.add_clause([-y] + [-var(o, col) for o in b])
        s.add_clause(ys)
    if not s.solve():
        s.delete()
        return None
    model = set(x for x in s.get_model() if x > 0)
    s.delete()
    return [next(col for col in range(c) if var(o, col) in model) for o in range(k)]


def coloring_ok(chi, parts):
    """chi 가 모든 분할에서 단색이 아닌 블록을 하나는 가지는가(직접 확인)."""
    return all(any(len(set(chi[o] for o in b)) > 1 for b in block_lists(p)) for p in parts)


def brute_colors(k, parts, c):
    """c^k 개 색칠 전수로 같은 일을 한다(작은 k 의 점검용)."""
    n = c ** k
    idx = np.arange(n, dtype=np.int64)
    cols = [(idx // (c ** o)) % c for o in range(k)]
    ok = np.ones(n, dtype=bool)
    for p in parts:
        some = np.zeros(n, dtype=bool)
        for b in block_lists(p):
            nonconst = np.zeros(n, dtype=bool)
            for o in b[1:]:
                nonconst |= cols[o] != cols[b[0]]
            some |= nonconst
        ok &= some
    return bool(ok.any())


BRUTE_LIMIT = 3_000_000


def min_colors(k, parts):
    """(c, 점검 방식). c 개 색으로 되는 가장 작은 c >= 3(안 나타나는 유형이므로 2 개로는 안 된다)."""
    for c in range(3, k + 1):
        chi = solve_colors(k, parts, c)
        if chi is None:
            continue
        if not coloring_ok(chi, parts):
            sys.exit("내부 오류: SAT 모형이 조건을 만족하지 않음")
        if c ** k <= BRUTE_LIMIT and not brute_colors(k, parts, c):
            sys.exit("내부 오류: 전수가 SAT 모형과 다름")
        if c == 3:
            return 3, "증인"
        if (c - 1) ** k <= BRUTE_LIMIT:
            if brute_colors(k, parts, c - 1):
                sys.exit("내부 오류: SAT 불가능 판정이 전수와 다름")
            return c, "전수"
        if solve_colors(k, parts, c - 1, Glucose4) is not None:
            sys.exit("내부 오류: 두 풀이기의 판정이 다름")
        return c, "다른풀이기"
    sys.exit("내부 오류: 어떤 색 수로도 안 됨(닫힘이 아닌가)")


def shape_str(shape):
    return ";".join("%sx%d" % ("".join(str(a) for a in key) if key else "-", v) for key, v in sorted(shape.items()))


def read_gap_absent(path):
    """type_driven_absent.g 출력의 K 줄에서 안 나타나는 K 의 (|K|, k, 궤도 크기) 다중집합."""
    c = Counter()
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("K "):
                mt = re.match(r"K (\d+) (\d+) (\d+) (\d+) \[(.*?)\] (\d+) (\d+) (\d+)", line)
                ci, kk, ordK, k, sizes, closed, absent, coarse = mt.groups()
                if int(absent):
                    c[(int(ordK), int(k), tuple(int(x) for x in sizes.replace(" ", "").split(",") if x != ""))] += 1
    return c


def fmt_dist(d):
    return ", ".join("%s: %d" % (k_, v) for k_, v in sorted(d.items(), key=lambda kv: (isinstance(kv[0], str), str(kv[0]).zfill(3))))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tmax", type=int, default=8)
    ap.add_argument("--gap", action="append", default=[])
    ap.add_argument("--no-colors", action="store_true", help="필요한 값의 수 c 를 구하지 않는다")
    ap.add_argument("files", nargs="+")
    a = ap.parse_args()
    want_c = HAVE_SAT and not a.no_colors
    gaps = {}
    for g in a.gap:
        mm = re.search(r"_m(\d+)\.txt$", g)
        gaps[int(mm.group(1))] = g
    allrecs = defaultdict(list)
    how = Counter()
    for path in a.files:
        t0 = time.time()
        m, blocks = parse_export(path)
        print("# ===== %s (m=%s)" % (path, m))
        dist = Counter()
        nrows = nclosed = nskip = nabs = 0
        for blk in blocks:
            for row in blk["rows"]:
                nrows += 1
                if row["skip"]:
                    nskip += 1
                    continue
                if not row["closed"]:
                    continue
                nclosed += 1
                k = row["k"]
                ab, lc, nparts, shape = analyze_row(k, row["parts"], a.tmax)
                if not ab:
                    continue
                nabs += 1
                if lc is None and k <= a.tmax:
                    sys.exit("내부 오류: k <= tmax 인데 국소 덮개가 없음")
                lcs = lc if lc is not None else ">%d" % a.tmax
                dist[lcs] += 1
                if want_c:
                    cc, hw = min_colors(k, row["parts"])
                    how[hw] += 1
                else:
                    cc = "?"
                og = odd_girth(k, row["parts"])
                if og is not None and lc is not None and lc > og:
                    sys.exit("내부 오류: lc 가 쌍 병합 그래프의 홀수 둘레보다 큼")
                if (lc == 3) != (og == 3):
                    sys.exit("내부 오류: lc = 3 과 삼각형의 유무가 다름")
                shp = shape_str(shape) if shape is not None else "-"
                print("LC %s %d %d %d %d %d [%s] %s %s %d %s" % (m, blk["ci"], blk["order"], row["kk"], row["ordK"], k,
                      ",".join(map(str, row["sizes"])), lcs, cc, nparts, shp))
                allrecs[m].append(dict(A=blk["order"], K=row["ordK"], k=k, sizes=row["sizes"], lc=lcs, c=cc, np=nparts, shape=shp, og=og))
        print("SUMLC m=%s K줄 %d, 분할 없이 내보낸 줄(skip) %d, 닫힌 K(분할 있음) %d, 그 가운데 안 나타남 %d" % (m, nrows, nskip, nclosed, nabs))
        print("SUMLC m=%s lc 분포 %s" % (m, fmt_dist(dist)))
        if m in gaps:
            rest = read_gap_absent(gaps[m]) - Counter((r["K"], r["k"], r["sizes"]) for r in allrecs[m])
            print("SKIPABS m=%s 분할 없이 내보낸 줄에 있는 안 나타남 %d개 (GAP 출력의 안 나타남에서 위 목록을 뺀 값)" % (m, sum(rest.values())))
            for key, v in sorted(rest.items()):
                print("SKIPABS m=%s |K|=%d k=%d [%s] 개수 %d" % (m, key[0], key[1], ",".join(map(str, key[2])), v))
        print("# 걸린 시간 %.1f초" % (time.time() - t0))
        sys.stdout.flush()
    print("# ===== 요약")
    tot = [r for m in sorted(allrecs) for r in allrecs[m]]
    for m in sorted(allrecs):
        rs = allrecs[m]
        irr = [r for r in rs if r["lc"] == r["k"]]
        print("SUM m=%d 안 나타남(분할 있음) %d개, lc 분포 %s" % (m, len(rs), fmt_dist(Counter(r["lc"] for r in rs))))
        print("SUM m=%d lc = k 인 것 %d개, 그 가운데 k <= 4 인 것 %d개, k >= 5 인 것 %d개" % (
            m, len(irr), sum(1 for r in irr if r["k"] <= 4), sum(1 for r in irr if r["k"] >= 5)))
        print("SUM m=%d lc <= 4 인 것 %d개(lc = 3: %d, lc = 4: %d)" % (
            m, sum(1 for r in rs if isinstance(r["lc"], int) and r["lc"] <= 4),
            sum(1 for r in rs if r["lc"] == 3), sum(1 for r in rs if r["lc"] == 4)))
        grp = Counter()
        for r in irr:
            if r["k"] >= 5:
                grp[(r["k"], r["K"], r["sizes"], r["np"], r["shape"])] += 1
        for key, v in sorted(grp.items()):
            print("IRR m=%d k=%d |K|=%d [%s] 분할 %d 모양 %s 개수 %d" % (m, key[0], key[1], ",".join(map(str, key[2])), key[3], key[4], v))
        two = [r for r in rs if r["A"] & (r["A"] - 1) == 0]
        non = [r for r in rs if r["A"] & (r["A"] - 1) != 0]
        print("SUM m=%d |A| 가 2의 거듭제곱(P 가 2-군)인 것 %d개, lc 분포 %s" % (m, len(two), fmt_dist(Counter(r["lc"] for r in two))))
        print("SUM m=%d |A| 가 2의 거듭제곱이 아닌 것 %d개, lc 분포 %s" % (m, len(non), fmt_dist(Counter(r["lc"] for r in non))))
        big = Counter((r["k"], r["lc"]) for r in rs if isinstance(r["lc"], int) and 5 <= r["lc"] < r["k"])
        for key, v in sorted(big.items()):
            print("RED m=%d k=%d lc=%d 개수 %d" % (m, key[0], key[1], v))
    print("SUMALL 안 나타남(분할 있음) %d개, lc 분포 %s" % (len(tot), fmt_dist(Counter(r["lc"] for r in tot))))
    print("SUMALL lc = k 인 것 %d개(k <= 4: %d, k >= 5: %d), lc <= 4 인 것 %d개" % (
        sum(1 for r in tot if r["lc"] == r["k"]), sum(1 for r in tot if r["lc"] == r["k"] and r["k"] <= 4),
        sum(1 for r in tot if r["lc"] == r["k"] and r["k"] >= 5), sum(1 for r in tot if isinstance(r["lc"], int) and r["lc"] <= 4)))
    two = [r for r in tot if r["A"] & (r["A"] - 1) == 0]
    non = [r for r in tot if r["A"] & (r["A"] - 1) != 0]
    print("SUMALL |A| 가 2의 거듭제곱인 것 %d개, lc 분포 %s" % (len(two), fmt_dist(Counter(r["lc"] for r in two))))
    print("SUMALL |A| 가 2의 거듭제곱이 아닌 것 %d개, lc 분포 %s" % (len(non), fmt_dist(Counter(r["lc"] for r in non))))
    print("SUMALL k >= 9 인 것 %d개, 그 가운데 lc >= 6 인 것 %d개" % (
        sum(1 for r in tot if r["k"] >= 9), sum(1 for r in tot if r["k"] >= 9 and isinstance(r["lc"], int) and r["lc"] >= 6)))
    bykk = defaultdict(Counter)
    for r in tot:
        bykk[r["k"]][r["lc"]] += 1
    for k_ in sorted(bykk):
        print("KTAB k=%d 유형 %d개, lc 분포 %s" % (k_, sum(bykk[k_].values()), fmt_dist(bykk[k_])))
    withog = [r for r in tot if r["og"] is not None]
    print("SUMODD 쌍 병합 그래프 M 이 이분 그래프가 아닌 유형 %d개, 홀수 둘레 분포 %s" % (len(withog), fmt_dist(Counter(r["og"] for r in withog))))
    print("SUMODD 그 가운데 lc = 홀수 둘레 %d개, lc < 홀수 둘레 %d개 (lc > 홀수 둘레는 0개로 단언함)" % (
        sum(1 for r in withog if r["lc"] == r["og"]), sum(1 for r in withog if r["lc"] < r["og"])))
    print("SUMODD lc = 3 인 유형 %d개는 모두 M 에 삼각형이 있고, lc >= 4 인 유형 가운데 M 에 삼각형이 있는 것은 %d개" % (
        sum(1 for r in tot if r["lc"] == 3), sum(1 for r in tot if r["lc"] != 3 and r["og"] == 3)))
    byog = defaultdict(Counter)
    for r in withog:
        byog[r["og"]][r["lc"]] += 1
    for g_ in sorted(byog):
        print("SUMODD 홀수 둘레 %d 인 유형 %d개, lc 분포 %s" % (g_, sum(byog[g_].values()), fmt_dist(byog[g_])))
    print("SUMODD M 이 이분 그래프인 유형 %d개, lc 분포 %s" % (
        len(tot) - len(withog), fmt_dist(Counter(r["lc"] for r in tot if r["og"] is None))))
    if want_c:
        print("SUMC 필요한 값의 수 c 분포 %s (점검 방식: %s)" % (fmt_dist(Counter(r["c"] for r in tot)), fmt_dist(how)))
        print("SUMC |A| 가 2의 거듭제곱인 것의 c 분포 %s, 아닌 것의 c 분포 %s" % (
            fmt_dist(Counter(r["c"] for r in two)), fmt_dist(Counter(r["c"] for r in non))))
        for m in sorted(allrecs):
            print("SUMC m=%d c 분포 %s" % (m, fmt_dist(Counter(r["c"] for r in allrecs[m]))))
        for m in sorted(allrecs):
            for r in sorted((r for r in allrecs[m] if r["c"] != 3), key=lambda r: (r["k"], r["A"], r["K"])):
                print("C4 m=%d c=%s |A|=%d |K|=%d k=%d [%s] lc=%s" % (m, r["c"], r["A"], r["K"], r["k"], ",".join(map(str, r["sizes"])), r["lc"]))
    else:
        print("# python-sat 이 없어 필요한 값의 수 c 는 구하지 않았다")


if __name__ == "__main__":
    main()
