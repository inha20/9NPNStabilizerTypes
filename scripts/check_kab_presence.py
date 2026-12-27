# scripts/check_kab_presence.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (22)의 명제 KP: K_{a,b}(Z를 보존하고 V/Z 위에서 항등인 군; dim Z = a, dim V/Z = b, m = a + b, A = GL(m,2))의 c를 점검한다.
# 명제 KP의 주장: a >= 2, b >= 2이면 c(K_{a,b}) = D_b이고 D_b는 GL(b,2)가 PG(b-1,2)의 점 2^b - 1개 위에서 갖는 구별수이다
# (D_2, D_3, D_4 = 3, 4, 3이고 b >= 5이면 D_b = 2; 곧 b >= 5이면 K_{a,b}는 나타난다). 이 스크립트는 그 증명이 쓰는 색칠을 실제로 만들어
# 색칠의 AGL(m,2) 안 안정화군이 K와 같음을 계산으로 확인한다.
# 색칠 chi는 V = F_2^m에서 0(색 alpha), Z - 0(색 beta), V/Z의 0 아닌 잉여류 x + Z(색 chibar(x))로 준다. 점 v의 좌표: 낮은 a비트가 Z, 높은 b비트가 잉여류 번호이다.
# 안정화군 위수는 check_tensor_presence.py와 같은 방법으로 센다(두 색이 아닌 여러 색으로 넓혔다):
#   S = Stab_AGL(chi)(각 색을 지키는 아핀 변환), S0 = Stab_GL(chi) = S 안에서 0을 고정하는 것이라 하자. S의 0의 궤도는
#   O = {y : chi(y) = chi(0)이고 v -> chi(v + y)가 chi와 GL-동치} 이므로 |S| = |S0| * |O|이다.
#   GL(m,2)는 PG(m-1,2)의 자기동형군이므로(m >= 3) GL-동치 여부는 점-선 결합 그래프(점을 색별로 칠함)의 pynauty 인증서(와 색 부류 크기)가 같은지로 판정한다.
#   S0 = K이고 O = {0}이면 S = K이다(K는 색칠을 지킨다). K가 색칠을 지키므로 O는 K-불변이고, y는 잉여류마다 대표 하나만 보면 된다.
# 쓰는 법(저장소 맨 위 폴더; pynauty 필요):
#   python3 -I scripts/check_kab_presence.py validate 시도수 씨앗   (m <= 6: 위 공식을 평면 설계의 자기동형군 위수와 견준다; 무작위 K-불변 색칠, 안정화군이 K보다 큰 색칠 포함)
#   python3 -I scripts/check_kab_presence.py dist 최대b 씨앗         (PG(b-1,2)의 구별 색칠을 b = 2, ..., 최대b에서 찾는다; 색 수는 D_b)
#   python3 -I scripts/check_kab_presence.py verify a b 씨앗         (K_{a,b}의 증명용 색칠을 만들고 Stab_AGL = K를 확인한다; 색 수 = D_b)
#   python3 -I scripts/check_kab_presence.py inflate a b 시도수 씨앗 (명제 INF의 색칠을 PG(b-1,2)의 임의의 색칠에서 만들어 Stab_AGL = K_{Z,H}(H = 색칠의 GL(b,2) 안 안정자군)임을 확인한다)
#   python3 -I scripts/check_kab_presence.py ce a r                 (정리 CE의 K(m = 2r)를 팽창한 K_{Z,K}, m = a + 2r의 명제 INF 색칠이 Stab_AGL = K_{Z,K}임을 확인한다; a = 2, r = 3이 m = 8)
import sys
import random
import time
import hashlib
from pynauty import Graph, autgrp, certificate

DB = {2: 3, 3: 4, 4: 3}   # D_b (b >= 5이면 2); 값은 노트 (22)와 notes/check_gl_point_distinguishing_output.txt 에서 온다


def db(b):
    return DB.get(b, 2)


def gl_order(r):
    n = 1
    for i in range(r):
        n *= (2 ** r - 2 ** i)
    return n


def k_order(a, b):
    return gl_order(a) * 2 ** (a * b)


def projective_lines(N):
    lines = []
    for x in range(1, N + 1):
        for y in range(x + 1, N + 1):
            z = x ^ y
            if z > y:
                lines.append((x, y, z))
    return lines


def make_graph(N, lines, classes):
    # classes: 색 번호 순서의 점 목록들(점은 1..N). 빈 부류는 건너뛰되 부류 크기 열은 키에 넣는다.
    adj = {}
    for j, (x, y, z) in enumerate(lines):
        adj[N + j] = [x - 1, y - 1, z - 1]
    parts = [set(v - 1 for v in c) for c in classes if c]
    parts.append(set(range(N, N + len(lines))))
    sizes = tuple(len(c) for c in classes)
    return Graph(N + len(lines), directed=False, adjacency_dict=adj, vertex_coloring=parts), sizes


def stab_order(N, lines, classes):
    g, _ = make_graph(N, lines, classes)
    gens, g1, g2, orbs, norb = autgrp(g)
    return int(round(g1 * 10 ** g2))


def cert_key(N, lines, classes):
    g, sizes = make_graph(N, lines, classes)
    return (sizes, hashlib.sha256(certificate(g)).hexdigest())


def classes_of(chi, ncol, N, shift):
    # 점 v (1..N)를 색 chi(v ^ shift)별로 나눈다
    cl = [[] for _ in range(ncol)]
    for v in range(1, N + 1):
        cl[chi[v ^ shift]].append(v)
    return cl


def orbit_of_zero(chi, ncol, N, lines, ys):
    # ys 중 y != 0, chi(y) = chi(0)이고 v -> chi(v + y)가 chi와 GL-동치인 것들
    base = cert_key(N, lines, classes_of(chi, ncol, N, 0))
    out = []
    for y in ys:
        if y == 0 or chi[y] != chi[0]:
            continue
        if cert_key(N, lines, classes_of(chi, ncol, N, y)) == base:
            out.append(y)
    return out


def build_chi(a, b, alpha, beta, chibar):
    # chibar: 길이 2^b의 목록(칸 0은 쓰지 않음)
    m = a + b
    chi = [None] * (2 ** m)
    for v in range(2 ** m):
        x = v >> a
        if v == 0:
            chi[v] = alpha
        elif x == 0:
            chi[v] = beta
        else:
            chi[v] = chibar[x]
    return chi


def periodic(S, b):
    # S가 F_2^b의 부분집합으로서 S + t = S인 t != 0이 있는가
    Sset = set(S)
    for t in range(1, 2 ** b):
        if all((x ^ t) in Sset for x in Sset):
            return True
    return False


def find_distinguishing(b, ncol, rnd, need_aperiodic_class, maxtries=100000):
    # PG(b-1,2)의 점 1..2^b-1을 ncol색으로 칠해 GL(b,2) 안정자군이 자명하게 한다(점-선 그래프의 자기동형군 위수가 1).
    # need_aperiodic_class이면 비어 있지 않고 주기가 없는 색 부류가 하나 이상 있어야 한다.
    N = 2 ** b - 1
    lines = projective_lines(N)
    for it in range(1, maxtries + 1):
        col = [0] * (N + 1)
        for v in range(1, N + 1):
            col[v] = rnd.randrange(ncol)
        classes = [[v for v in range(1, N + 1) if col[v] == c] for c in range(ncol)]
        if stab_order(N, lines, classes) != 1:
            continue
        if need_aperiodic_class and not any(c and not periodic(c, b) for c in classes):
            continue
        return col, classes, it
    return None, None, maxtries


def dist(maxb, seed):
    rnd = random.Random(seed)
    for b in range(2, maxb + 1):
        ncol = db(b)
        t0 = time.time()
        if b == 2:
            classes = [[1], [2], [3]]
            it = 0
        else:
            col, classes, it = find_distinguishing(b, ncol, rnd, ncol >= 3)
            if col is None:
                print('DIST b=%d: %d색 구별 색칠을 찾지 못했다' % (b, ncol), flush=True)
                continue
        N = 2 ** b - 1
        lines = projective_lines(N)
        so = stab_order(N, lines, classes)
        per = [bool(c) and periodic(c, b) for c in classes]
        if ncol == 2:
            # 구별 색칠의 부류는 주기가 없다(주기 t가 있으면 중심 t인 변환 x -> x + phi(x) t가 안정자군에 든다)
            assert so != 1 or not any(per)
        print('DIST b=%d: D_b=%d색, %d번째 시도에서 |Stab_GL(b,2)|=%d인 색칠을 찾음, 부류 크기 %s, 부류별 주기 있음 %s (%.0f초)' % (
            b, ncol, it, so, [len(c) for c in classes], per, time.time() - t0), flush=True)


def verify(a, b, seed):
    rnd = random.Random(seed)
    m = a + b
    N = 2 ** m - 1
    ncol = db(b)
    t0 = time.time()
    print('KPV a=%d b=%d m=%d |K|=%d D_b=%d 씨앗=%d' % (a, b, m, k_order(a, b), ncol, seed), flush=True)
    delta = None
    if b == 2:
        # 세 잉여류에 서로 다른 세 색; alpha=0, beta=1, delta=2(한 잉여류뿐이라 주기 없음)
        chibar = [None, 0, 1, 2]
        classes_b = [[1], [2], [3]]
        alpha, beta, delta = 0, 1, 2
    else:
        col, classes_b, it = find_distinguishing(b, ncol, rnd, ncol >= 3)
        if col is None:
            print('KPV 구별 색칠을 찾지 못했다', flush=True)
            return
        chibar = col
        if ncol == 2:
            # 두 색: 0은 색 1(S의 색), Z - 0은 색 0. S = 색 1인 잉여류 번호 집합(주기 없음).
            alpha, beta = 1, 0
        else:
            # 세 색 이상: 주기가 없고 비어 있지 않은 부류를 delta로 두고 나머지 가운데 두 색을 alpha, beta로 쓴다.
            cands = [c for c in range(ncol) if classes_b[c] and not periodic(classes_b[c], b)]
            delta = cands[0]
            rest = [c for c in range(ncol) if c != delta]
            alpha, beta = rest[0], rest[1]
    print('KPV 구별 색칠: 부류 크기 %s, alpha(0의 색)=%d, beta(Z-0의 색)=%d%s' % (
        [len(c) for c in classes_b], alpha, beta, '' if delta is None else ', delta(주기 없는 부류)=%d' % delta), flush=True)
    chi = build_chi(a, b, alpha, beta, chibar)
    lines = projective_lines(N)
    classes0 = classes_of(chi, ncol, N, 0)
    s0 = stab_order(N, lines, classes0)
    print('KPV |Stab_GL(chi)| = %d (|K| = %d)%s (%.0f초)' % (s0, k_order(a, b), ' 같다' if s0 == k_order(a, b) else ' 다르다', time.time() - t0), flush=True)
    # y의 후보: chi(y) = chi(0)인 잉여류마다 대표 하나(낮은 a비트 0)
    ys = [x << a for x in range(1, 2 ** b) if chi[x << a] == chi[0]]
    print('KPV 시험할 y(chi(y)=chi(0)인 잉여류 대표) %d개' % len(ys), flush=True)
    base = cert_key(N, lines, classes0)
    bad = []
    for y in ys:
        same = (cert_key(N, lines, classes_of(chi, ncol, N, y)) == base)
        print('KPV   y = 잉여류 %d의 대표 %d: v -> chi(v + y)가 chi와 GL-동치? %s (%.0f초)' % (y >> a, y, '예' if same else '아니오', time.time() - t0), flush=True)
        if same:
            bad.append(y)
    if s0 == k_order(a, b) and not bad:
        print('KPV 결과: a=%d b=%d: Stab_AGL(chi) = K (위수 %d)이므로 c <= %d = D_b; D_b <= c이므로 c = %d%s (%.0f초)' % (
            a, b, k_order(a, b), ncol, ncol, ' (나타남)' if ncol == 2 else ' (안 나타남)', time.time() - t0), flush=True)
    else:
        print('KPV 결과: a=%d b=%d: 이 색칠의 Stab_AGL이 K보다 크다(|S0|=%d, 평행이동 동치 y %d개)' % (a, b, s0, len(bad)), flush=True)


def affine_stab_order(m, classes0):
    # classes0: 0을 포함한 색 부류들(점은 0..2^m-1)을 지키는 AGL(m,2)의 부분군의 위수(평면 설계 그래프; m <= 6에서 쓴다)
    n = 2 ** m
    blocks = []
    for x in range(n):
        for y in range(x + 1, n):
            for z in range(y + 1, n):
                w = x ^ y ^ z
                if w > z:
                    blocks.append((x, y, z, w))
    adj = {n + j: list(bl) for j, bl in enumerate(blocks)}
    parts = [set(c) for c in classes0 if c]
    parts.append(set(range(n, n + len(blocks))))
    g = Graph(n + len(blocks), directed=False, adjacency_dict=adj, vertex_coloring=parts)
    gens, g1, g2, orbs, norb = autgrp(g)
    return int(round(g1 * 10 ** g2))


def validate(ntries, seed):
    rnd = random.Random(seed)
    bad = 0
    done = 0
    for (a, b) in [(2, 2), (3, 2), (2, 3), (4, 2), (3, 3), (2, 4)]:
        m = a + b
        N = 2 ** m - 1
        lines = projective_lines(N)
        for it in range(1, ntries + 1):
            ncol = rnd.choice([2, 3, 3, 4])
            # K-불변 색칠: 0, Z - 0, 잉여류마다 임의의 색(무작위; 안정화군이 K보다 커도 된다)
            chibar = [None] + [rnd.randrange(ncol) for _ in range(2 ** b - 1)]
            alpha, beta = rnd.randrange(ncol), rnd.randrange(ncol)
            chi = build_chi(a, b, alpha, beta, chibar)
            classes0 = classes_of(chi, ncol, N, 0)
            s0 = stab_order(N, lines, classes0)
            oy = orbit_of_zero(chi, ncol, N, lines, range(1, N + 1))
            formula = s0 * (1 + len(oy))
            full = [[v for v in range(2 ** m) if chi[v] == c] for c in range(ncol)]
            direct = affine_stab_order(m, full)
            ok = (formula == direct)
            bad += (not ok)
            done += 1
            print('KPV 검증 a=%d b=%d 색 %d개 alpha=%d beta=%d: |S0|=%d, 0의 궤도 크기 %d, 공식 %d, 평면 설계 %d%s%s' % (
                a, b, ncol, alpha, beta, s0, 1 + len(oy), formula, direct, ' 일치' if ok else ' 불일치',
                ' (=|K|)' if direct == k_order(a, b) else ''), flush=True)
    print('KPV 검증 요약: 시도 %d개 중 불일치 %d개' % (done, bad), flush=True)

def gl_perm(cols, b):
    # 기저 벡터 e_i의 상이 cols[i](비트 벡터)인 선형사상이 점 1..2^b-1 위에 일으키는 순열(목록; 칸 0은 0)
    perm = [0] * (2 ** b)
    for x in range(1, 2 ** b):
        y = 0
        for i in range(b):
            if (x >> i) & 1:
                y ^= cols[i]
        perm[x] = y
    return perm


def random_invertible(b, rnd):
    while True:
        cols = [rnd.randrange(1, 2 ** b) for _ in range(b)]
        span = {0}
        ok = True
        for c in cols:
            if c in span:
                ok = False
                break
            span |= {s ^ c for s in span}
        if ok:
            return cols


def perm_mul(p, q):
    return [p[q[x]] for x in range(len(p))]


def prime_order_element(b, rnd):
    # 무작위 가역행렬의 거듭제곱으로 위수가 소수인 원소(순열)를 만든다(항등원이면 다시 뽑는다)
    n = 2 ** b
    while True:
        g = gl_perm(random_invertible(b, rnd), b)
        order = 1
        h = g[:]
        ident = list(range(n))
        while h != ident:
            h = perm_mul(g, h)
            order += 1
        primes = [p for p in range(2, order + 1) if order % p == 0 and all(p % q for q in range(2, p))]
        if not primes:
            continue
        p = rnd.choice(primes)
        e = order // p
        r = ident[:]
        for _ in range(e):
            r = perm_mul(g, r)
        return r


def orbit_colouring(b, gens, k, rnd):
    # 순열 gens가 낳는 군의 궤도마다 k색 가운데 하나를 준다
    n = 2 ** b
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for perm in gens:
        for x in range(1, n):
            ra, rb = find(x), find(perm[x])
            if ra != rb:
                parent[ra] = rb
    reps = sorted({find(x) for x in range(1, n)})
    colour_of = {r: rnd.randrange(k) for r in reps}
    return [None] + [colour_of[find(x)] for x in range(1, n)]


def flag_colouring(b, rnd):
    # 임의의 부분공간 U1, U2에 대해 점 x의 색 = [x in U1] + 2 [x in U2]
    def rand_subspace():
        d = rnd.randrange(1, b)
        span = {0}
        for _ in range(d):
            g = rnd.randrange(1, 2 ** b)
            span |= {s ^ g for s in span}
        return span
    u1, u2 = rand_subspace(), rand_subspace()
    return [None] + [(x in u1) + 2 * (x in u2) for x in range(1, 2 ** b)]


def stab_info(N, lines, classes):
    g, _ = make_graph(N, lines, classes)
    gens, g1, g2, orbs, norb = autgrp(g)
    return int(round(g1 * 10 ** g2))


def inflate(a, b, ntries, seed):
    # 명제 INF의 증명이 쓰는 색칠을 점 PG(b-1,2)의 임의의(최소가 아니어도 좋은) 색칠에서 만들어 Stab_AGL(chi) = K_{Z,H}를 센다.
    # H = chibar의 GL(b,2) 안 안정자군(pynauty로 위수를 구한다), |K_{Z,H}| = |H| |GL(a,2)| 2^(ab).
    rnd = random.Random(seed)
    m = a + b
    N = 2 ** m - 1
    Nb = 2 ** b - 1
    lines = projective_lines(N)
    lines_b = projective_lines(Nb)
    t0 = time.time()
    bad = 0
    stats = {}
    nontriv = 0
    print('INFV a=%d b=%d m=%d 시도 %d개 씨앗=%d' % (a, b, m, ntries, seed), flush=True)
    for it in range(1, ntries + 1):
        kind = ['무작위', '무작위', '소수 위수 원소 하나의 궤도', '소수 위수 원소 하나의 궤도', '부분공간 둘', '소수 위수 원소 둘의 궤도'][it % 6]
        k0 = rnd.choice([3, 4, 5]) if it % 6 in (0, 2, 5) else rnd.choice([2, 3, 4, 5])
        if kind == '무작위':
            colb = [None] + [rnd.randrange(k0) for _ in range(Nb)]
        elif kind == '소수 위수 원소 하나의 궤도':
            colb = orbit_colouring(b, [prime_order_element(b, rnd)], k0, rnd)
        elif kind == '부분공간 둘':
            colb = flag_colouring(b, rnd)
        else:
            colb = orbit_colouring(b, [prime_order_element(b, rnd), prime_order_element(b, rnd)], k0, rnd)
        used = sorted(set(colb[1:]))
        relabel = {c: i for i, c in enumerate(used)}
        colb = [None] + [relabel[colb[x]] for x in range(1, Nb + 1)]
        k = len(used)
        classes_b = [[x for x in range(1, Nb + 1) if colb[x] == c] for c in range(k)]
        hord = stab_info(Nb, lines_b, classes_b)
        korder = hord * gl_order(a) * 2 ** (a * b)
        odd = [c for c in range(k) if len(classes_b[c]) % 2 == 1]
        assert odd, '2^b - 1이 홀수이므로 홀수 크기 부류가 있어야 한다'
        delta = rnd.choice(odd)
        if k >= 3:
            rest = [c for c in range(k) if c != delta]
            rnd.shuffle(rest)
            alpha, beta = rest[0], rest[1]
            ncol = k
            case = '증명 (라)형(색 3개 이상)'
        elif k == 2:
            alpha, beta = delta, 1 - delta
            ncol = 2
            case = '증명 (마)형(색 2개)'
        else:
            alpha, beta = 0, 1
            ncol = 2
            case = '증명 (마)형(색 1개; H = GL)'
        chi = build_chi(a, b, alpha, beta, colb)
        classes0 = classes_of(chi, ncol, N, 0)
        s0 = stab_order(N, lines, classes0)
        # y의 후보: Z - 0의 점 하나(y = 1)와 chi(y) = chi(0)인 잉여류마다 대표 하나(낮은 a비트 0)
        ys = ([1] if chi[1] == chi[0] else []) + [x << a for x in range(1, 2 ** b) if chi[x << a] == chi[0]]
        base = cert_key(N, lines, classes0)
        same = [y for y in ys if cert_key(N, lines, classes_of(chi, ncol, N, y)) == base]
        ok = (s0 == korder and not same)
        bad += (not ok)
        nontriv += (hord > 1)
        stats[case] = stats.get(case, 0) + 1
        print('INFV %3d %s: k=%d 부류 크기 %s |H|=%d alpha=%d beta=%d delta=%d(홀수 부류) %s: |Stab_GL(chi)|=%d |K|=%d 시험한 y %d개 중 평행이동 동치 %d개 %s (%.0f초)' % (
            it, kind, k, [len(c) for c in classes_b], hord, alpha, beta, delta, case, s0, korder, len(ys), len(same),
            '일치(Stab_AGL = K)' if ok else '불일치', time.time() - t0), flush=True)
    print('INFV 요약 a=%d b=%d: 시도 %d개 중 불일치 %d개, |H| > 1인 색칠 %d개, 유형별 %s (%.0f초)' % (
        a, b, ntries, bad, nontriv, stats, time.time() - t0), flush=True)

def ce_colouring(r):
    # 정리 CE의 K(= GL(r,2) x C_2; V = U + U, m = 2r)의 Omega 위 궤도로 PG(2r-1,2)의 점을 칠한다.
    # 점 x = (u1, u2)(낮은 r비트가 u1, 높은 r비트가 u2): 색 0 = {u1 = u2}(크기 2^r - 1, 홀수), 색 1 = {u1, u2 중 정확히 하나가 0}, 색 2 = 나머지
    b = 2 * r
    colb = [None]
    for x in range(1, 2 ** b):
        u1, u2 = x & (2 ** r - 1), x >> r
        if u1 == u2:
            colb.append(0)
        elif u1 == 0 or u2 == 0:
            colb.append(1)
        else:
            colb.append(2)
    return colb


def ce_inflate(a, r):
    # 정리 CE의 K를 팽창한 K_{Z,K}(m = a + 2r)에 대해 명제 INF의 색칠(색 3개)이 Stab_AGL = K_{Z,K}임을 확인한다.
    # 홀수 크기 부류는 색 0뿐이므로 delta = 0이고 (alpha, beta)는 (1, 2), (2, 1) 둘 다 본다. y는 K-궤도마다 하나(H-궤도 대표의 잉여류)만 본다.
    b = 2 * r
    m = a + b
    N = 2 ** m - 1
    Nb = 2 ** b - 1
    t0 = time.time()
    lines = projective_lines(N)
    lines_b = projective_lines(Nb)
    colb = ce_colouring(r)
    classes_b = [[x for x in range(1, Nb + 1) if colb[x] == c] for c in range(3)]
    gb, _ = make_graph(Nb, lines_b, classes_b)
    gens, g1, g2, orbs, norb = autgrp(gb)
    hord = int(round(g1 * 10 ** g2))
    print('CEV a=%d r=%d m=%d: 몫 색칠의 부류 크기 %s, |Stab_GL(%d,2)| = %d (정리 CE: |GL(r,2)| * 2 = %d), H-궤도 %d개 (%.0f초)' % (
        a, r, m, [len(c) for c in classes_b], b, hord, gl_order(r) * 2, len({orbs[x - 1] for x in range(1, Nb + 1)}), time.time() - t0), flush=True)
    korder = hord * gl_order(a) * 2 ** (a * b)
    reps = {}
    for x in range(1, Nb + 1):
        reps.setdefault(orbs[x - 1], x)
    for (alpha, beta) in [(1, 2), (2, 1)]:
        chi = build_chi(a, b, alpha, beta, colb)
        classes0 = classes_of(chi, 3, N, 0)
        s0 = stab_order(N, lines, classes0)
        ys = [x << a for x in sorted(reps.values()) if chi[x << a] == chi[0]]
        base = cert_key(N, lines, classes0)
        same = [y for y in ys if cert_key(N, lines, classes_of(chi, 3, N, y)) == base]
        ok = (s0 == korder and not same)
        print('CEV alpha=%d beta=%d: |Stab_GL(chi)| = %d, |K_{Z,K}| = |K| |GL(a,2)| 2^(ab) = %d, 시험한 y %d개(K-궤도마다 하나) 중 평행이동 동치 %d개 %s (%.0f초)' % (
            alpha, beta, s0, korder, len(ys), len(same), '일치(Stab_AGL = K_{Z,K})' if ok else '불일치', time.time() - t0), flush=True)


def main():
    mode = sys.argv[1]
    if mode == 'validate':
        validate(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == 'dist':
        dist(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == 'verify':
        verify(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif mode == 'inflate':
        inflate(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    elif mode == 'ce':
        ce_inflate(int(sys.argv[2]), int(sys.argv[3]))
    else:
        raise SystemExit('모드는 validate, dist, verify, inflate, ce')


main()
