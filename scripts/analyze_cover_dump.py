#!/usr/bin/env python3
# scripts/analyze_cover_dump.py (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_pstar_lattice_dump.g 와 scripts/check_d1_fpf_lattice_dump.g 의 출력(LAT/H/원자/END 덩어리)을 읽어
# 노트 3절 "일반 n (7)" (파)의 명제 CV(덮개 정식화)를 수치로 확인하고 분포를 낸다.
#   (1) 원자 H 마다 H-궤도 분할 π(H) 가 만드는 부분공간 U_H = {c ∈ F_2^k : c 는 π(H) 의 블록마다 상수} 를 잡고
#       f_덮개 = 2^k - |∪ U_H| 를 포함·배제로 센다(U_H 의 교집합은 분할의 합집합(연결 성분)의 블록 수 b 로 2^b).
#       이 값이 뫼비우스 공식값 f = Σ_H μ(K,H) 2^(k_H) 와(그리고 있으면 직접 센 값과) 같은지 모든 K 에서 견준다.
#   (2) 모든 원자가 쌍 병합(δ = 1)이면 쌍 병합 그래프(꼭짓점 = K-궤도, 변 = 원자)의 이분성과 연결 성분 수를 구해
#       "이분이면 f = 2^(성분 수), 이분이 아니면 f = 0" 을 견준다.
#   (3) 원자 수 t, δ 의 분포, Σ 2^-δ, 단일 K-궤도가 좋은지(모든 원자의 지지에 드는 궤도) 등을 표로 낸다.
# 쓰는 법: python3 scripts/analyze_cover_dump.py [--list] <덤프 파일>... (파일마다 따로 요약하고 마지막에 전체 요약; --list 이면 좋은 단일 궤도가 없는 K 를 모두 나열한다)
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
                cur = dict(name=m.group(1), m=int(m.group(2)), A=int(m.group(3)), K=int(m.group(4)), k=int(m.group(5)),
                           orbs=ints(m.group(6)), kA=int(m.group(7)), f=int(m.group(8)), mu=int(m.group(9)),
                           direct=None if m.group(10) == '-' else int(m.group(10)), H={}, atoms=None, src=path, sec=sec)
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


def n_blocks_join(parts, k):
    parent = list(range(k))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for p in parts:
        first = {}
        for i, c in enumerate(p):
            if c in first:
                a, b = find(first[c]), find(i)
                if a != b:
                    parent[a] = b
            else:
                first[c] = i
    return len({find(i) for i in range(k)})


def union_size(parts, k):
    t = len(parts)
    tot = 0
    for r in range(1, t + 1):
        for S in itertools.combinations(range(t), r):
            tot += (-1) ** (r + 1) * 2 ** n_blocks_join([parts[i] for i in S], k)
    return tot


def pair_graph(parts, k):
    """모든 분할이 쌍 병합(블록 하나가 크기 2, 나머지는 1)이면 변 목록, 아니면 None"""
    edges = []
    for p in parts:
        cnt = collections.Counter(p)
        big = [c for c, v in cnt.items() if v > 1]
        if len(big) != 1 or cnt[big[0]] != 2:
            return None
        edges.append(tuple(i for i, c in enumerate(p) if c == big[0]))
    return edges


def bipartite_components(edges, k):
    adj = [[] for _ in range(k)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    col = [None] * k
    ncomp = 0
    bip = True
    for s in range(k):
        if col[s] is not None:
            continue
        ncomp += 1
        col[s] = 0
        stack = [s]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if col[v] is None:
                    col[v] = 1 - col[u]
                    stack.append(v)
                elif col[v] == col[u]:
                    bip = False
    return bip, ncomp


def analyze(recs, label, out, listing=False):
    n = len(recs)
    bad_cover = bad_direct = bad_graph = 0
    tdist = collections.Counter()
    profile = collections.Counter()
    nograph = 0
    sumgt1 = []
    nogood_orbit = []
    f2 = []
    mu0 = []
    allpair = 0
    rows_bip = collections.Counter()
    for r in recs:
        k = r['k']
        parts = [r['H'][a]['part'] for a in r['atoms']]
        for a in r['atoms']:
            assert len(r['H'][a]['part']) == k
        fcov = 2 ** k - union_size(parts, k)
        if fcov != r['f']:
            bad_cover += 1
            out.write('CVFAIL %s k=%d f=%d f_덮개=%d\n' % (r['name'], k, r['f'], fcov))
        if r['direct'] is not None and r['direct'] != r['f']:
            bad_direct += 1
            out.write('DIRECTFAIL %s f=%d 직접=%d\n' % (r['name'], r['f'], r['direct']))
        deltas = sorted(k - len(set(p)) for p in parts)
        tdist[len(parts)] += 1
        profile[tuple(deltas)] += 1
        s = sum(Fraction(1, 2 ** d) for d in deltas)
        if s > 1:
            sumgt1.append((r, deltas, s))
        edges = pair_graph(parts, k)
        if edges is not None:
            allpair += 1
            bip, nc = bipartite_components(edges, k)
            pred = 2 ** nc if bip else 0
            rows_bip[(bip, nc == 1)] += 1
            if pred != r['f']:
                bad_graph += 1
                out.write('GRAPHFAIL %s f=%d 예측=%d 이분=%s 성분=%d\n' % (r['name'], r['f'], pred, bip, nc))
        else:
            nograph += 1
        supp = None
        for p in parts:
            cnt = collections.Counter(p)
            sp = {i for i, c in enumerate(p) if cnt[c] > 1}
            supp = sp if supp is None else (supp & sp)
        if not supp:
            nogood_orbit.append(r)
        if r['f'] == 2:
            f2.append(r)
        if r['mu'] == 0:
            mu0.append(r)
    out.write('==== %s: K %d개 ====\n' % (label, n))
    out.write('명제 CV 점검(f_덮개 = 뫼비우스 f): 어긋난 K %d개; 직접 센 값과 어긋난 K %d개(직접 센 K %d개)\n'
              % (bad_cover, bad_direct, sum(1 for r in recs if r['direct'] is not None)))
    out.write('원자 수 t 의 분포: %s\n' % sorted(tdist.items()))
    out.write('δ 꼴(정렬)의 분포: %s\n' % sorted(profile.items()))
    out.write('모든 원자가 쌍 병합인 K: %d개(그래프 점검에서 어긋난 K %d개); (이분, 연결) 분포 %s; 쌍 병합이 아닌 원자가 있는 K %d개\n'
              % (allpair, bad_graph, sorted(rows_bip.items()), nograph))
    out.write('Σ 2^-δ > 1 인 K: %d개' % len(sumgt1))
    if sumgt1:
        out.write(' (f 의 분포 %s; 최소 f %d)' % (sorted(collections.Counter(r['f'] for r, d, s in sumgt1).items()), min(r['f'] for r, d, s in sumgt1)))
    out.write('\n')
    out.write('좋은 단일 K-궤도가 없는 K(모든 원자의 지지의 교집합이 빔): %d개; 그 가운데 좋은 W 가 없는 K %d개\n'
              % (len(nogood_orbit), sum(1 for r in nogood_orbit if r['f'] == 0)))
    out.write('f(K) = 0 인 K: %d개; f(K) = 2 인 K: %d개; μ(K,A) = 0 인 K: %d개 (그 f 의 최솟값 %s)\n'
              % (sum(1 for r in recs if r['f'] == 0), len(f2), len(mu0), min((r['f'] for r in mu0), default='-')))
    if listing:
        for r in nogood_orbit:
            out.write('  좋은 단일 궤도 없음: %s k=%d 궤도 %s f=%d 원자 %d개 δ %s\n'
                      % (r['name'], r['k'], r['orbs'], r['f'], len(r['atoms']), sorted(r['k'] - len(set(r['H'][a]['part'])) for a in r['atoms'])))
    # Σ 2^-δ > 1 인 K 의 모양별 묶음: (δ 꼴, 쌍 병합 그래프의 (변 수, 꼭짓점 수(고립 제외), 성분 수, 이분, 차수 열)) -> K 수, f 의 값들
    grp = collections.defaultdict(list)
    for r, deltas, s_ in sumgt1:
        parts = [r['H'][a]['part'] for a in r['atoms']]
        edges = pair_graph(parts, r['k'])
        if edges is not None:
            bip, nc = bipartite_components(edges, r['k'])
            deg = collections.Counter(v for e in edges for v in e)
            verts = len(deg)
            comps = bipartite_components(edges, r['k'])[1] - (r['k'] - verts)
            sig = ('쌍병합만', tuple(deltas), len(edges), verts, comps, bip, tuple(sorted(deg.values())))
        else:
            sig = ('혼합', tuple(deltas))
        grp[sig].append(r['f'])
    for sig, fs in sorted(grp.items(), key=lambda x: str(x[0])):
        out.write('  Σ>1 모양 %s: K %d개, f %s\n' % (sig, len(fs), sorted(set(fs))))
    return dict(n=n, bad=bad_cover + bad_direct + bad_graph, tdist=tdist)


def main():
    out = sys.stdout
    allrecs = []
    tot_bad = 0
    listing = '--list' in sys.argv[1:]
    for path in [a for a in sys.argv[1:] if not a.startswith('--')]:
        recs = parse(path)
        groups = collections.OrderedDict()
        for r in recs:
            groups.setdefault(r['sec'], []).append(r)
        for sec, rs in groups.items():
            label = path.split('/')[-1] + (' ' + sec if sec else '')
            res = analyze(rs, label, out, listing)
            tot_bad += res['bad']
        allrecs += recs
    out.write('# 전체: K %d개, 어긋남 %d개\n' % (len(allrecs), tot_bad))


if __name__ == '__main__':
    main()
