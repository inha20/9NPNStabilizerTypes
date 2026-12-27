# scripts/check_tensor_presence.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (21) 뒷부분: K = GL(r,2) (x) 1 (V = U (x) F_2^t, dim U = r, m = r t, A = GL(m,2);
# 곧 U의 t개 사본 위의 대각 GL(r,2))에서 두 색 색칠 (W, 나머지)의 AGL(m,2) 안 안정화군이 K인 W를 찾아 (A, K)가 나타남(c = 2)을 보인다.
# check_tensor_copies.py는 m <= 6에서만 AG(m,2)의 평면 설계(m = 8이면 평면 690,880개)로 이것을 셌다. 여기서는 설계 없이 센다:
#   S = Stab_AGL(W) (W는 0을 품지 않는 부분집합), S0 = Stab_GL(W)이라 하자. 사영 (a, t) -> t 아래 S의 0의 궤도는
#   {t : 어떤 a in GL(m,2)에 대해 a(W) = W + t} = {t : W + t와 W가 GL-동치}이다(a(W) + t = W와 같은 말이고, 이때 x -> a x + t가 S의 원소이다).
#   그러므로 |S| = |S0| * #{t in V : W + t가 W와 GL-동치}이다(t = 0은 항상 센다; t in W이면 0 in W + t라 동치가 아니다).
#   S = K이면 S0 = K이고 t != 0은 하나도 없어야 한다. K가 W를 지키므로 t와 k(t)는 같은 동치 여부를 주어
#   t는 K-궤도 대표만 보면 된다. GL-동치 여부는 PG(m-1,2)의 점-선 결합 그래프(점을 W 안/밖으로 칠함)의 pynauty 인증서가 같은지로 판정한다.
# 큰 W를 쓰면 시험할 t가 적다: W0가 K-궤도 j개의 합집합이면 W1 = (V에서 0과 W0를 뺀 것)도 Stab_GL이 같고(GL이 0이 아닌 벡터를 치환하므로),
# W1의 바깥 t는 W0 안의 K-궤도 j개뿐이다. 그래서 W1을 시험한다. 시험하는 색칠은 두 부류 W1과 V - W1(0 포함)이다.
# GL(m,2)의 작용은 m >= 3에서 PG(m-1,2)의 자기동형군이다(점-선 그래프 방법의 전제). K-궤도: x를 r x t 행렬(행 i = x의 비트 i*t .. i*t+t-1)로 읽었을 때 행공간이 같은 벡터들의 집합이다.
# 쓰는 법(저장소 맨 위 폴더; pynauty 필요):
#   python3 -I scripts/check_tensor_presence.py validate r t 시도수 씨앗   (m <= 6: 위 공식을 평면 설계의 위수와 견준다)
#   python3 -I scripts/check_tensor_presence.py run r t j 씨앗              (K-궤도 j개의 합집합 W0를 뽑아 W1 = 보집합을 시험한다)
import sys
import random
import time
import hashlib
import itertools
from pynauty import Graph, autgrp, certificate


def gl_order(r):
    n = 1
    for i in range(r):
        n *= (2 ** r - 2 ** i)
    return n


def k_orbits(r, t):
    m = r * t
    N = 2 ** m - 1

    def rows(v):
        return [(v >> (i * t)) & ((1 << t) - 1) for i in range(r)]

    def rowspace(rs):
        sp = {0}
        for x in rs:
            sp |= {y ^ x for y in sp}
        return frozenset(sp)

    labels = {}
    for v in range(1, N + 1):
        labels.setdefault(rowspace(rows(v)), []).append(v)
    items = sorted(labels.items(), key=lambda kv: (len(kv[1]), kv[1][0]))
    return m, N, [o for _, o in items], [rs for rs, _ in items]


def projective_lines(N):
    lines = []
    for x in range(1, N + 1):
        for y in range(x + 1, N + 1):
            z = x ^ y
            if z > y:
                lines.append((x, y, z))
    return lines


def make_graph(N, lines, W):
    adj = {}
    for j, (x, y, z) in enumerate(lines):
        adj[N + j] = [x - 1, y - 1, z - 1]
    inside = set(v - 1 for v in W)
    outside = set(range(N)) - inside
    line_vertices = set(range(N, N + len(lines)))
    parts = [s for s in (inside, outside, line_vertices) if s]
    return Graph(N + len(lines), directed=False, adjacency_dict=adj, vertex_coloring=parts)


def stab_order(N, lines, W):
    gens, g1, g2, orbs, norb = autgrp(make_graph(N, lines, W))
    return int(round(g1 * 10 ** g2))


def cert_hash(N, lines, W):
    c = certificate(make_graph(N, lines, W))
    return hashlib.sha256(c).hexdigest()


def affine_stab_order(m, W):
    n = 2 ** m
    blocks = []
    for x in range(n):
        for y in range(x + 1, n):
            for z in range(y + 1, n):
                w = x ^ y ^ z
                if w > z:
                    blocks.append((x, y, z, w))
    adj = {n + j: list(b) for j, b in enumerate(blocks)}
    inside = set(W)
    outside = set(range(n)) - inside
    parts = [s for s in (inside, outside, set(range(n, n + len(blocks)))) if s]
    g = Graph(n + len(blocks), directed=False, adjacency_dict=adj, vertex_coloring=parts)
    gens, g1, g2, orbs, norb = autgrp(g)
    return int(round(g1 * 10 ** g2))


def gl_t_matrices(t):
    # GL(t,2)의 모든 원소를 t x t 행렬(행 비트마스크 t개의 튜플)로 나열한다
    out = []
    for rows in itertools.product(range(1, 2 ** t), repeat=t):
        sp = {0}
        ok = True
        for x in rows:
            if x in sp:
                ok = False
                break
            sp |= {y ^ x for y in sp}
        if ok:
            out.append(rows)
    return out


def act_rowspace(rs, g):
    # 행벡터 y를 y*g로 보낸다(g의 행 i = 기저벡터 i의 상)
    def img(y):
        v = 0
        for i, row in enumerate(g):
            if (y >> i) & 1:
                v ^= row
        return v
    return frozenset(img(y) for y in rs)


def validate(r, t, ntries, seed):
    m, N, orbs, rss = k_orbits(r, t)
    print('PRS 검증 r=%d t=%d m=%d |K|=%d k=%d 씨앗=%d' % (r, t, m, gl_order(r), len(orbs), seed), flush=True)
    lines = projective_lines(N)
    rnd = random.Random(seed)
    bad = 0
    done = 0
    for it in range(1, ntries + 1):
        chosen = [o for o in orbs if rnd.random() < 0.5]
        W = [v for o in chosen for v in o]
        if not W or len(W) == N:
            continue
        done += 1
        a = stab_order(N, lines, W)
        h0 = cert_hash(N, lines, W)
        cnt = 0
        inW = set(W)
        for tt in range(0, N + 1):
            if tt in inW:
                continue
            Wt = [w ^ tt for w in W]
            if cert_hash(N, lines, Wt) == h0:
                cnt += 1
        b = affine_stab_order(m, W)
        ok = (a * cnt == b)
        bad += (not ok)
        print('PRS 검증 시도 %d: 고른 궤도 %d개, |W|=%d, |Stab_GL|=%d, 동치인 t의 수=%d, 공식 %d, 평면 설계 %d%s%s' % (
            it, len(chosen), len(W), a, cnt, a * cnt, b, ' 일치' if ok else ' 불일치', ' good' if a == gl_order(r) else ''), flush=True)
    print('PRS 검증 요약: 시도 %d개 중 불일치 %d개' % (done, bad), flush=True)


def run(r, t, j, seed):
    m, N, orbs, rss = k_orbits(r, t)
    k = len(orbs)
    print('PRS 실행 r=%d t=%d m=%d |K|=%d k=%d 궤도 크기=%s j=%d 씨앗=%d' % (r, t, m, gl_order(r), k, sorted(len(o) for o in orbs), j, seed), flush=True)
    lines = projective_lines(N)
    rnd = random.Random(seed)
    mats = gl_t_matrices(t)
    index = {rs: i for i, rs in enumerate(rss)}
    # GL(t,2)가 K-궤도들에 일으키는 치환(정규화군 몫의 작용)
    perms = []
    for g in mats:
        perms.append(tuple(index[act_rowspace(rs, g)] for rs in rss))
    print('PRS GL(%d,2)의 원소 %d개가 궤도 %d개에 작용' % (t, len(perms), k), flush=True)
    t0 = time.time()
    tried = 0
    while True:
        C = frozenset(rnd.sample(range(k), j))
        stab = sum(1 for p in perms if frozenset(p[i] for i in C) == C)
        if stab != 1:
            continue
        tried += 1
        if tried > 60:
            print('PRS 후보 60개를 시험했으나 good인 것이 없어 멈춘다', flush=True)
            return
        W0 = [v for i in sorted(C) for v in orbs[i]]
        W1 = sorted(set(range(1, N + 1)) - set(W0))
        t1 = time.time()
        a = stab_order(N, lines, W1)
        print('PRS 후보 %d: 궤도 번호 %s (크기 %s), |W0|=%d, |W1|=%d, 몫의 안정자 1, |Stab_GL(W1)|=%d%s (%.0f초)' % (
            tried, sorted(C), [len(orbs[i]) for i in sorted(C)], len(W0), len(W1), a, ' good' if a == gl_order(r) else '', time.time() - t1), flush=True)
        if a != gl_order(r):
            continue
        h1 = cert_hash(N, lines, W1)
        equiv = []
        for i in sorted(C):
            tt = orbs[i][0]
            Wt = [w ^ tt for w in W1]
            if 0 in Wt:
                raise SystemExit('내부 오류: W1 + t가 0을 품는다')
            same = (cert_hash(N, lines, Wt) == h1)
            equiv.append(same)
            print('PRS   t = 궤도 %d의 대표 %d: W1 + t와 W1이 GL-동치? %s (%.0f초)' % (i, tt, '예' if same else '아니오', time.time() - t0), flush=True)
        if not any(equiv):
            print('PRS 결과: r=%d t=%d: Stab_AGL(W1) = K (위수 %d)이므로 c = 2이고 (A, K)는 나타난다 (%.0f초)' % (r, t, gl_order(r), time.time() - t0), flush=True)
            return
        print('PRS 결과: 이 후보는 평행이동 동치가 있어 Stab_AGL이 K보다 크다; 다음 후보로', flush=True)


def main():
    mode = sys.argv[1]
    r, t = int(sys.argv[2]), int(sys.argv[3])
    if mode == 'validate':
        validate(r, t, int(sys.argv[4]), int(sys.argv[5]))
    elif mode == 'run':
        run(r, t, int(sys.argv[4]), int(sys.argv[5]))
    else:
        raise SystemExit('모드는 validate나 run')


main()
