# scripts/check_linear_b6_duality_c.py (Claude가 쓴 코드이고 저자 검토 전이다; pynauty가 필요하다)
# 노트 3절 (23)의 (16): GL(6,2)의 점에서 닫힌 군 H와 쌍대 군 tau(H)에서 점 색칠의 최소 색 수 c를 센다.
#   PG(5,2)의 점 63개와 직선 651개의 결합 그래프(직선은 {x, y, x+y})에서 점 정점을 색칠하면 색칠 보존 자기동형군의 위수가 G = GL(6,2) 안에서 색칠의 안정자군 Stab_G(chi)의 위수와 같다.
#   H-궤도들을 정확히 s개의 부류로 묶는 분할(s = 2, 3, ..., MAXC)마다 위수가 |H|이면(안정자군이 H) 그 s가 c이다. 분할을 s가 작은 것부터, 같은 s에서는 열거 순서로 훑는다.
# 입력: 표본 파일(scripts/sample_linear_b6_closed.g의 출력; CLASSGENS), 쌍대 파일(scripts/export_linear_b6_duals.g의 출력; VECS, DUALGENS, ORDERS).
# 쓰는 법(저장소 맨 위 폴더): python3 -I scripts/check_linear_b6_duality_c.py 표본파일 쌍대파일 출력파일 MAXC KMAX3 TMAX [LO HI]
#   MAXC: 센 색 수의 상한(보통 3). KMAX3: 궤도 수가 이 값 이하인 류에서만 MAXC까지 보고 더 큰 류는 2색까지만 본다. TMAX: 군 하나(H 또는 쌍대 쪽 하나)당 초 단위 제한. LO, HI: 처리할 류 번호의 구간 [LO, HI)(0부터).
#   출력 파일에는 이어 쓴다(다시 돌리기 전에 지운다). 옵션 --only 번호,번호,...(1부터; 류 번호)를 주면 그 류만 센다(시간 제한으로 미정이던 류를 더 긴 TMAX로 다시 셀 때 쓴다).
# 요약(저장소 맨 위 폴더): python3 -I scripts/check_linear_b6_duality_c.py summary MAXC KMAX3 출력파일 [출력파일 ...] — 같은 류가 여러 줄이면(시간 제한으로 미정이었던 류를 더 긴 TMAX로 다시 센 줄) 두 쪽이 모두 결정된 마지막 줄을 쓰고, 결정된 류에서 c(H)와 c(쌍대)가 같은지, 분포, 점 궤도 크기의 모음이 다른 류 수를 "C6 요약" 줄로 낸다.
# 출력 줄: "C6 류=i |H|=.. k=.. 점궤도(H)=[..] 점궤도(쌍대)=[..] c(H)=.. c(쌍대)=.. 시도=[..] 초=[..]". c=s는 최소 색 수이고 c=0은 상한 MAXC(k가 KMAX3보다 크면 2)까지의 어느 분할도 안정자군이 H가 아니라는 뜻(색이 더 필요하다), c=None은 시간 제한이다.
import sys, re, ast, time, itertools, math
from collections import Counter
import pynauty

def load(path, var):
    s = open(path).read()
    m = re.search(var + r"\s*:=\s*(.*?);\s*(?:\n|$)", s, re.S)
    txt = re.sub(r"\[\s*(\d+)\s*\.\.\s*(\d+)\s*\]", lambda mm: "[" + ",".join(str(i) for i in range(int(mm.group(1)), int(mm.group(2)) + 1)) + "]", m.group(1))
    return ast.literal_eval(txt)

def setparts(k, s):
    # {0..k-1}를 정확히 s개의 부류로 나누는 방법(제한 성장 문자열)
    a = [0] * k
    def rec(i, mx):
        if i == k:
            if mx + 1 == s:
                yield tuple(a)
            return
        if mx + 1 + (k - i) < s:
            return
        for c in range(0, min(mx + 2, s)):
            a[i] = c
            yield from rec(i + 1, max(mx, c))
    if k >= 1:
        a[0] = 0
        yield from rec(1, 0)

class Stab:
    def __init__(self, vecs):
        n = len(vecs)
        self.n = n
        pos = {tuple(v): i for i, v in enumerate(vecs)}
        enc = [int(''.join(str(x) for x in v), 2) for v in vecs]
        byenc = {e: i for i, e in enumerate(enc)}
        lines = set()
        for i in range(n):
            for j in range(i + 1, n):
                x = byenc[enc[i] ^ enc[j]]
                lines.add(tuple(sorted((i, j, x))))
        self.lines = sorted(lines)
        adj = {i: [] for i in range(n + len(self.lines))}
        for li, L in enumerate(self.lines):
            v = n + li
            for p in L:
                adj[v].append(p)
        self.g = pynauty.Graph(n + len(self.lines), directed=False, adjacency_dict=adj)
        self.linev = set(range(n, n + len(self.lines)))
    def order(self, classes):
        # classes: 점 번호(0 기준) 집합들의 목록(점 전체를 나눈다)
        self.g.set_vertex_coloring([set(c) for c in classes if c] + [self.linev])
        gens, g1, g2, orbits, norb = pynauty.autgrp(self.g)
        return int(round(g1 * 10 ** g2))

def orbits_of(gens, n):
    seen = [False] * n; orbs = []
    for s in range(n):
        if seen[s]: continue
        orb = [s]; seen[s] = True; i = 0
        while i < len(orb):
            x = orb[i]; i += 1
            for g in gens:
                y = g[x] - 1
                if not seen[y]:
                    seen[y] = True; orb.append(y)
        orbs.append(orb)
    return orbs

def cmin(st, orbs, Hord, maxc, tmax):
    k = len(orbs)
    t0 = time.time(); calls = 0
    for s in range(2, maxc + 1):
        for part in setparts(k, s):
            classes = [[] for _ in range(s)]
            for oi, c in enumerate(part):
                classes[c].extend(orbs[oi])
            calls += 1
            if st.order(classes) == Hord:
                return s, calls
            if time.time() - t0 > tmax:
                return None, calls
    return 0, calls   # maxc까지 없음

def main():
    only = None
    if "--only" in sys.argv:
        k = sys.argv.index("--only")
        only = set(int(x) for x in sys.argv[k + 1].split(","))
        del sys.argv[k:k + 2]
    sam, dual, out = sys.argv[1], sys.argv[2], sys.argv[3]
    maxc = int(sys.argv[4]); kmax3 = int(sys.argv[5]); tmax = float(sys.argv[6])
    lo = int(sys.argv[7]) if len(sys.argv) > 7 else 0
    hi = int(sys.argv[8]) if len(sys.argv) > 8 else 10**9
    CLASSGENS = load(sam, "CLASSGENS")
    VECS = load(dual, "VECS"); DUALGENS = load(dual, "DUALGENS"); ORDERS = load(dual, "ORDERS")
    st = Stab(VECS)
    n = len(VECS)
    f = open(out, "a")
    for i in range(len(CLASSGENS)):
        if i < lo or i >= hi: continue
        if only is not None and (i + 1) not in only: continue
        H = CLASSGENS[i]; D = DUALGENS[i]; o = ORDERS[i]
        oh = orbits_of(H, n) if H else [[x] for x in range(n)]
        od = orbits_of(D, n) if D else [[x] for x in range(n)]
        k = len(oh)
        res = []
        for tag, orbs in (("H", oh), ("D", od)):
            mc = maxc if k <= kmax3 else 2
            t0 = time.time()
            c, calls = cmin(st, orbs, o, mc, tmax)
            res.append((tag, c, calls, round(time.time() - t0, 1)))
        line = "C6 류=%d |H|=%d k=%d 점궤도(H)=%s 점궤도(쌍대)=%s c(H)=%s c(쌍대)=%s 시도=%s 초=%s" % (
            i + 1, o, k, sorted(len(x) for x in oh), sorted(len(x) for x in od),
            res[0][1], res[1][1], [res[0][2], res[1][2]], [res[0][3], res[1][3]])
        print(line, flush=True)
        f.write(line + "\n"); f.flush()

def summary():
    maxc = int(sys.argv[2]); kmax3 = int(sys.argv[3]); files = sys.argv[4:]
    pat = re.compile(r"C6 류=(\d+) \|H\|=(\d+) k=(\d+) 점궤도\(H\)=(\[[^\]]*\]) 점궤도\(쌍대\)=(\[[^\]]*\]) c\(H\)=(\S+) c\(쌍대\)=(\S+) ")
    best = {}
    for fn in files:
        for line in open(fn, encoding="utf-8"):
            m = pat.match(line)
            if not m:
                continue
            i = int(m.group(1))
            rec = dict(order=int(m.group(2)), k=int(m.group(3)), oh=m.group(4), od=m.group(5), ch=m.group(6), cd=m.group(7))
            decided = rec["ch"] != "None" and rec["cd"] != "None"
            if i not in best or decided or not (best[i]["ch"] != "None" and best[i]["cd"] != "None"):
                best[i] = rec
    dec = {i: r for i, r in best.items() if r["ch"] != "None" and r["cd"] != "None"}
    und = [i for i in best if i not in dec]
    print("C6 요약: 류 %d개를 셌고 두 쪽이 모두 결정된 류 %d개, 시간 제한으로 미정인 류 %d개" % (len(best), len(dec), len(und)))
    mism = [i for i, r in dec.items() if r["ch"] != r["cd"]]
    print("C6 요약: 결정된 류에서 c(H) != c(쌍대)인 류 %d개 %s" % (len(mism), sorted(mism)[:20]))
    def label(r):
        cap = maxc if r["k"] <= kmax3 else 2
        c = r["ch"]
        if c == "0":
            return "c>=%d" % (cap + 1)
        return "c=%s" % c
    cnt = Counter(label(r) for r in dec.values())
    print("C6 요약: 결정된 류의 분포(MAXC=%d, 궤도 수 %d 이하는 %d색까지, 더 큰 류는 2색까지) %s" % (maxc, kmax3, maxc, sorted(cnt.items())))
    odiff = [i for i, r in dec.items() if sorted(ast.literal_eval(r["oh"])) != sorted(ast.literal_eval(r["od"]))]
    print("C6 요약: 점 궤도 크기의 모음이 H와 쌍대에서 다른 류 %d개(결정된 류 %d개 가운데)" % (len(odiff), len(dec)))
    ks = Counter(r["k"] for r in dec.values())
    print("C6 요약: 결정된 류의 궤도 수 k의 분포 %s" % sorted(ks.items()))
    if und:
        print("C6 요약: 미정인 류 번호 %s" % sorted(und)[:60])


if len(sys.argv) > 1 and sys.argv[1] == "summary":
    summary()
else:
    main()
