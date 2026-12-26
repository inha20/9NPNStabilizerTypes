#!/usr/bin/env python3
# scripts/analyze_cover_components.py (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_pstar_lattice_dump.g 와 scripts/check_d1_fpf_lattice_dump.g 의 출력(LAT/H/원자/END 덩어리)을 읽어
# 노트 3절 "일반 n (7)" (파)의 (19)에 적은 서브 에이전트 P4의 구조 보조정리(L, M, Σ, C)를 수치로 점검한다.
# 서브 에이전트의 분석 코드를 보지 않고 정의에서 새로 짠 것이다.
#   (1) 원자들의 지지집합(π(H)의 한 점이 아닌 블록에 든 K-궤도들)을 초변으로 하는 초그래프의 연결 성분 𝒪_1..𝒪_s 를 구하고
#       B_j = F_2^{𝒪_j} 에서 모든 원자 H (𝒪_j 에 든 것)의 U_H 밖에 있는 벡터의 집합을 직접 센다.
#       M1: f = Π |B_j|, M2: 모든 |B_j| 가 짝수(따라서 2^s | f).
#   (2) σ = 원자들의 분할의 합(합집합 쪽으로 가장 세밀한 분할); M3: σ 의 블록은 한 성분에 들고 s <= |σ|.
#       σ 를 궤도 분할로 가지는 닫힌 군 A_σ 가 격자에 있는지, 그 구간 [K, A_σ] 의 뫼비우스 값 μ(K,A_σ) 와
#       Σ2: f 를 [K,A_σ] 만으로 센 값(Σ_{H<=A_σ} μ(K,H) 2^{k_H})이 f 와 같은지,
#       교차절단: σ 가 A 의 궤도 분할이 아니면 μ(K,A) = 0 인지, M4: s > k_A 이면 μ(K,A) 가 짝수인지를 견준다.
#   (3) f > 0 을 보장하는 세 충분조건의 개수: (T) Σ_H 2^-δ_H <= 1(명제 T(b)), (C) 모든 성분 j 에서 Σ_{H in 성분 j} 2^-δ_H <= 1,
#       (Z) μ(K,A_σ) 가 홀수. 세 조건 가운데 적어도 하나가 서는 K 의 수와 서지 않는 K 의 수, f = 0 인 K 의 수.
#   (4) 쌍 병합(δ = 1) 원자만 있는 K 에서 쌍 병합 그래프의 홀수 사이클(삼각형 포함) 유무.
# 쓰는 법: python3 -I scripts/analyze_cover_components.py <덤프 파일>... (파일마다 구간별로 요약하고 마지막에 전체 요약)
import sys, re, itertools, collections
from fractions import Fraction

HDR = re.compile(r'^LAT (\S+) m=(\d+) \|A\|=(\d+) \|K\|=(\d+) k=(\d+) 궤도 \[([\d,]*)\] kA=(\d+) f=(-?\d+) mu=(-?\d+) 직접=(\S+)')
HLINE = re.compile(r'^\s+H (\d+) 위수=(\d+) kH=(\d+) mu=(-?\d+) 분할=\[([\d,]*)\]')
ALINE = re.compile(r'^\s+원자 \[([\d,]*)\]')


def ints(s):
    return [int(x) for x in s.split(',')] if s else []


def parse(path):
    recs = []
    cur = None
    sec = ''
    with open(path, encoding='utf-8') as fh:
        for line in fh:
            if line.startswith('# ====') and line.rstrip().endswith('===='):
                sec = line.strip('# =\n').strip()
                continue
            m = HDR.match(line)
            if m:
                cur = dict(name=m.group(1), m=int(m.group(2)), k=int(m.group(5)), kA=int(m.group(7)), f=int(m.group(8)),
                           mu=int(m.group(9)), H={}, atoms=None, sec=sec)
                continue
            if cur is None:
                continue
            m = HLINE.match(line)
            if m:
                cur['H'][int(m.group(1))] = dict(order=int(m.group(2)), kH=int(m.group(3)), mu=int(m.group(4)), part=ints(m.group(5)))
                continue
            m = ALINE.match(line)
            if m:
                cur['atoms'] = ints(m.group(1))
                continue
            if line.startswith('END'):
                recs.append(cur)
                cur = None
    return recs


def canon(p):
    mp = {}
    out = []
    for c in p:
        if c not in mp:
            mp[c] = len(mp)
        out.append(mp[c])
    return tuple(out)


def refines(p, q):
    d = {}
    for a, b in zip(p, q):
        if d.setdefault(a, b) != b:
            return False
    return True


class DSU:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        a, b = self.find(a), self.find(b)
        if a != b:
            self.p[a] = b


def join_parts(parts, k):
    d = DSU(k)
    for p in parts:
        first = {}
        for i, c in enumerate(p):
            if c in first:
                d.union(first[c], i)
            else:
                first[c] = i
    return canon([d.find(i) for i in range(k)])


def support(p):
    cnt = collections.Counter(p)
    return [i for i, c in enumerate(p) if cnt[c] > 1]


def in_U(c_bits, verts, p):
    """벡터 c (verts 의 순서대로 비트열)가 분할 p 의 블록마다 상수인가"""
    val = {}
    for pos, v in enumerate(verts):
        b = (c_bits >> pos) & 1
        blk = p[v]
        if val.setdefault(blk, b) != b:
            return False
    return True


def odd_cycle(edges, k):
    adj = [[] for _ in range(k)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    col = [None] * k
    for s in range(k):
        if col[s] is not None:
            continue
        col[s] = 0
        stack = [s]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if col[v] is None:
                    col[v] = 1 - col[u]
                    stack.append(v)
                elif col[v] == col[u]:
                    return True
    return False


def pair_edges(parts):
    edges = []
    for p in parts:
        cnt = collections.Counter(p)
        big = [c for c, v in cnt.items() if v > 1]
        if len(big) != 1 or cnt[big[0]] != 2:
            return None
        edges.append(tuple(i for i, c in enumerate(p) if c == big[0]))
    return edges


def analyze(recs, label, out):
    n = len(recs)
    cnt = collections.Counter()
    sdist = collections.Counter()
    nolist = []
    for r in recs:
        k = r['k']
        Hs = r['H']
        atoms = r['atoms']
        parts = [Hs[a]['part'] for a in atoms]
        deltas = [k - len(set(p)) for p in parts]
        # (1) 성분과 B_j
        d = DSU(k)
        for p in parts:
            sp = support(p)
            for v in sp[1:]:
                d.union(sp[0], v)
        comps = collections.defaultdict(list)
        for v in range(k):
            comps[d.find(v)].append(v)
        s = len(comps)
        prod = 1
        evens = True
        compsum = {}
        for root, verts in comps.items():
            idx = [i for i, p in enumerate(parts) if support(p) and d.find(support(p)[0]) == root]
            compsum[root] = sum(Fraction(1, 2 ** deltas[i]) for i in idx)
            nb = 0
            for c in range(2 ** len(verts)):
                if not any(in_U(c, verts, parts[i]) for i in idx):
                    nb += 1
            prod *= nb
            if nb % 2:
                evens = False
        cnt['M1 어긋남'] += (prod != r['f'])
        cnt['M2 어긋남'] += (not evens) + (r['f'] % (2 ** s) != 0)
        # (2) σ 와 A_σ
        sigma = join_parts(parts, k)
        nsig = len(set(sigma))
        cnt['M3 어긋남'] += (s > nsig)
        for blk in set(sigma):
            vs = [i for i in range(k) if sigma[i] == blk]
            if len({d.find(v) for v in vs}) != 1:
                cnt['M3 어긋남'] += 1
        canon_parts = {a: canon(Hs[a]['part']) for a in Hs}
        top = [a for a in Hs if canon_parts[a] == sigma]
        if len(top) != 1:
            cnt['A_σ 가 격자에 없음'] += 1
            continue
        sub = sorted([a for a in Hs if refines(canon_parts[a], sigma)], key=lambda a: Hs[a]['order'])
        mu = {}
        for a in sub:
            if len(set(canon_parts[a])) == k:
                mu[a] = 1
            else:
                mu[a] = -sum(mu[b] for b in sub if b in mu and b != a and refines(canon_parts[b], canon_parts[a]))
        mu_sig = mu[top[0]]
        f_sub = sum(mu[a] * 2 ** len(set(canon_parts[a])) for a in sub)
        cnt['Σ2 어긋남(f 를 [K,A_σ] 만으로 센 값)'] += (f_sub != r['f'])
        # 격자 전체의 뫼비우스 값과 덤프의 mu 비교(덤프의 H 는 위수 순)
        full = sorted(Hs, key=lambda a: Hs[a]['order'])
        mu_full = {}
        for a in full:
            if len(set(canon_parts[a])) == k:
                mu_full[a] = 1
            else:
                mu_full[a] = -sum(mu_full[b] for b in mu_full if refines(canon_parts[b], canon_parts[a]) and b != a)
        topA = full[-1]
        cnt['μ(K,A) 재계산 어긋남'] += (mu_full[topA] != r['mu'])
        sigma_is_A = (sigma == canon_parts[topA])
        if not sigma_is_A:
            cnt['σ != A 의 궤도 분할인 K'] += 1
            cnt['교차절단 어긋남(σ != π_A 인데 μ(K,A) != 0)'] += (r['mu'] != 0)
        if s > r['kA']:
            cnt['s > k_A 인 K'] += 1
            cnt['M4 어긋남(s > k_A 인데 μ(K,A) 홀수)'] += (r['mu'] % 2 != 0)
        # (3) 충분조건
        tot = sum(Fraction(1, 2 ** x) for x in deltas)
        eT = tot <= 1
        eC = all(v <= 1 for v in compsum.values())
        eZ = (mu_sig % 2 != 0)
        cnt['(T) 전체 합 <= 1'] += eT
        cnt['(C) 모든 성분합 <= 1'] += eC
        cnt['(Z) μ(K,A_σ) 홀수'] += eZ
        cnt['(Z) μ(K,A) 홀수'] += (r['mu'] % 2 != 0)
        cnt['(T), (C), (Z) 가운데 하나라도 섬'] += (eT or eC or eZ)
        cnt['(T), (C), (Z) 어느 것도 안 섬'] += (not (eT or eC or eZ))
        cnt['f = 0 인 K'] += (r['f'] == 0)
        if r['mu'] == 0:
            cnt['μ(K,A) = 0 인 K'] += 1
            cnt['μ(K,A) = 0 인 K 가운데 σ != A 의 궤도 분할'] += (not sigma_is_A)
            cnt['μ(K,A) = 0 인 K 가운데 μ(K,A_σ) 홀수'] += eZ
            cnt['μ(K,A) = 0 인 K 가운데 (T) 또는 (C)가 서는 K'] += (eT or eC)
        if not (eT or eC):
            nolist.append((r['name'], k, tuple(sorted(deltas)), s, mu_sig, r['f']))
        cnt['충분조건이 서는데 f = 0 인 K(이 값이 0이 아니면 보조정리 위반)'] += ((eT or eC or eZ) and r['f'] == 0)
        sdist[s] += 1
        # (4) 홀수 사이클
        edges = pair_edges(parts)
        if edges is not None:
            cnt['쌍 병합 원자만 있는 K'] += 1
            cnt['쌍 병합 원자만 있는 K 가운데 홀수 사이클이 있는 K'] += odd_cycle(edges, k)
    out.write('==== %s: K %d개 ====\n' % (label, n))
    for key in sorted(cnt):
        out.write('  %s: %d\n' % (key, cnt[key]))
    out.write('  성분 수 s 의 분포: %s\n' % sorted(sdist.items()))
    for row in nolist:
        out.write('  (T), (C) 둘 다 안 서는 K: %s k=%d δ 꼴 %s 성분 수 %d μ(K,A_σ)=%d f=%d\n' % row)
    return cnt


def main():
    out = sys.stdout
    total = collections.Counter()
    ntot = 0
    for path in [a for a in sys.argv[1:] if not a.startswith('--')]:
        recs = parse(path)
        groups = collections.OrderedDict()
        for r in recs:
            groups.setdefault(r['sec'], []).append(r)
        for sec, rs in groups.items():
            c = analyze(rs, path.split('/')[-1] + (' ' + sec if sec else ''), out)
            total.update(c)
            ntot += len(rs)
    out.write('==== 전체: K %d개 ====\n' % ntot)
    for key in sorted(total):
        out.write('  %s: %d\n' % (key, total[key]))


if __name__ == '__main__':
    main()
