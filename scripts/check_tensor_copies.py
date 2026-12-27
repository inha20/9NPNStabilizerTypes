# scripts/check_tensor_copies.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 "일반 n (7)" (파)의 (21): K = GL(r,2) (x) 1 (V = U (x) F_2^t, dim U = r, m = r t, A = GL(m,2);
# 곧 U의 t개 사본 위의 대각 GL(r,2))에서 K-궤도의 합집합 W를 무작위로 뽑아 Stab_GL(W)의 위수가 |K| = |GL(r,2)|인지 센다
# (f(K) > 0의 증인 찾기; K가 닫히고 고정 벡터가 없다는 것은 GAP 스크립트 check_pstar_tensor_family.g가 센다).
# GL(m,2)는 m >= 3에서 PG(m-1,2)의 자기동형군이다. 그래서 Stab_GL(W)는 다음 그래프의 자기동형군이다:
# 점 정점 = 0이 아닌 벡터, 선 정점 = 삼중 {x, y, x+y}(세 점과 이어진다), 점은 W 안/밖으로, 선은 한 색으로 칠한다. 위수는 pynauty의 autgrp로 구한다.
# K-궤도: x를 r x t 행렬(행 i = x의 비트 i*t .. i*t+t-1)로 읽었을 때 행공간이 같은 벡터들의 집합이다(노트 (21)).
# 쓰는 법(저장소 맨 위 폴더): python3 -I scripts/check_tensor_copies.py r t 시도수 씨앗     (pynauty 필요)
#   예: python3 -I scripts/check_tensor_copies.py 2 3 40 1
# 시도마다 K-궤도를 각각 확률 1/2로 골라 W를 만들고 Stab_GL(W)의 위수를 적는다. 위수가 |K|와 같으면 줄 끝에 good을 붙인다
# (그러면 f(K) > 0이다). m = 9에서는 한 번에 1분쯤 걸린다.
# m <= 6이면 good인 W마다 AGL(m,2) 안의 안정화군 Stab_AGL(W)의 위수도 구한다: AG(m,2)의 평면 {x, y, z, x+y+z}를 블록으로 하는 설계의
# 자기동형군이 AGL(m,2)이므로(m >= 3) 점(0 포함)을 W 안/밖으로 칠한 그 설계의 자기동형군 위수를 pynauty로 센다. 그 위수가 |K|이면
# 두 색 색칠 (W, 나머지)의 AGL 안 안정화군이 K이므로 c = 2이고 (A, K)는 나타난다(줄에 '나타남'을 붙인다).
import sys
import random
import time
from pynauty import Graph, autgrp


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
    return m, N, sorted(labels.values(), key=lambda o: (len(o), o[0]))


def projective_lines(N):
    lines = []
    for x in range(1, N + 1):
        for y in range(x + 1, N + 1):
            z = x ^ y
            if z > y:
                lines.append((x, y, z))
    return lines


def stab_order(N, lines, W):
    adj = {}
    for j, (x, y, z) in enumerate(lines):
        adj[N + j] = [x - 1, y - 1, z - 1]
    inside = set(v - 1 for v in W)
    outside = set(range(N)) - inside
    line_vertices = set(range(N, N + len(lines)))
    parts = [s for s in (inside, outside, line_vertices) if s]
    g = Graph(N + len(lines), directed=False, adjacency_dict=adj, vertex_coloring=parts)
    gens, g1, g2, orbs, norb = autgrp(g)
    return int(round(g1 * 10 ** g2))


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


def main():
    r, t, ntries, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    m, N, orbs = k_orbits(r, t)
    print('CPY r=%d t=%d m=%d |K|=%d k=%d 궤도 크기=%s 씨앗=%d' % (r, t, m, gl_order(r), len(orbs), sorted(len(o) for o in orbs), seed), flush=True)
    lines = projective_lines(N)
    rnd = random.Random(seed)
    good = 0
    done = 0
    t0 = time.time()
    for it in range(1, ntries + 1):
        chosen = [o for o in orbs if rnd.random() < 0.5]
        W = [v for o in chosen for v in o]
        if not W or len(W) == N:
            continue
        a = stab_order(N, lines, W)
        done += 1
        flag = (a == gl_order(r))
        good += flag
        extra = ''
        if flag and m <= 6:
            b = affine_stab_order(m, W)
            extra = ' |Stab_AGL(W)|=%d%s' % (b, ' 나타남' if b == gl_order(r) else '')
        print('CPY 시도 %d: 고른 궤도 %d개, |W|=%d, |Stab_GL(W)|=%d%s%s' % (it, len(chosen), len(W), a, ' good' if flag else '', extra), flush=True)
    print('CPY 요약: r=%d t=%d 시도 %d개 중 good %d개 (%.0f초)' % (r, t, done, good, time.time() - t0), flush=True)


main()
