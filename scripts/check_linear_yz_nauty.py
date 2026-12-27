# (Claude가 쓴 코드이고 저자 검토 전이다) 노트 3절 (23)의 (13): b = 12, G = GL(12,2), H = Y (x) GL(3,2) (Y <= GL(4,2))에서 색 수 c의 "상한 증명서"를 nauty(pynauty)로 찾고 다시 확인한다.
# 쓰임. scripts/search_linear_b6.g의 방법 YZ가 G 안의 안정화군 계산에서 끝내지 못한 다섯 류(Y = C3 x D10, S4(k = 10), C2 x A4, A4, C7)의 c를 정하는 데 썼다.
#   |N/H|와 D는 같은 GAP 스크립트에 옵션 CSKIP := true를 주어 c 없이 센 값이다(아래 자료의 gap).
# 설정. V = F_2^12 = F_2^4 (x) F_2^3은 4 x 3 행렬이다(비트 3i+k가 i행 k열). y in Y는 M -> y^T M, z in GL(3,2)는 M -> M z로 작용한다
#   (행벡터 v가 v (y (x) 1), v (1 (x) z)로 변하는 것과 같다). H = Y (x) GL(3,2)는 이 작용들이 만드는 군이고 |H| = |Y| * 168이다(F_2 위에서는 곱 Y x GL(3,2) -> GL(12,2)가 단사이다).
# 증명서(한쪽 방향). 색칠 chi가 점을 색 0, 1, (2)로 칠하고 색 1, 2의 점 집합 S가 H-궤도의 합집합이며 계수 12(F_2^12를 생성)라고 하자.
#   (1) Stab_G(chi)의 원소는 S 위의 치환으로 정해진다(S가 생성하므로 단사이다).
#   (2) 그 치환은 색 1, 2의 점 집합 각각과 S의 "직선"(a, b, a+b가 모두 S에 든 세 점) 전체의 집합을 보존한다.
#   점(색별)과 직선을 꼭짓점으로 하는 색칠된 그래프의 자기동형군 위수 |Aut|를 nauty로 구하면 |Stab_G(chi)| <= |Aut|이다(직선은 세 점으로 정해지므로 Aut는 점 위의 치환으로 정해진다).
#   또 H <= Stab_G(chi)이다. 따라서 |Aut| = |H|이면 Stab_G(chi) = H이고 c <= (쓴 색의 수)이다. |Aut| > |H|이면 아무것도 말해 주지 않는다(Aut에 선형이 아닌 치환이 들 수 있다).
#   색 수가 2이면 c <= 2이고 c >= 2이므로 c = 2이다. 색 수가 3이면 c <= 3이고, D = 3이면 c >= D로 c = 3이다.
# 거르기. 궤도 위의 N/H(곧 N_G(H)/H)의 0이 아닌 원소가 색칠을 지키면 그 원소의 들어올림이 Stab_G(chi)에는 들고 H에는 들지 않으므로 그런 색칠은 증명서가 될 수 없다.
#   탐색은 이런 색칠을 건너뛴다(자료 nh는 GAP 계산에서 온 입력이고, 증명서의 타당성은 이 입력과 무관하다).
# 사용법(저장소 맨 위 폴더에서):
#   python3 -I scripts/check_linear_yz_nauty.py            기록된 증명서를 모든 류에서 다시 계산해 확인한다(몇십 초)
#   python3 -I scripts/check_linear_yz_nauty.py 탐색 <류> <색 수> [점 수 한도 [거르기(예/아니오) [시도 한도]]]   증명서를 처음부터 찾는다(점 수 한도 기본 1000, 시도 한도 기본 3000)
# 필요한 것: Python 3, pynauty.
import sys
import pynauty

DIM = 12

# 류 자료. Y: Y의 위수, k: H의 궤도 수, sizes: 궤도 크기(크기, 최솟값 순), gap: GAP 실행값 [|N/H|, D](옵션 CSKIP),
# gens: Y의 생성원(4 x 4 행렬 한 개를 네 행의 비트열로 적었다), nh: N/H가 궤도(같은 순서)에 일으키는 치환의 생성원(탐색 때 거르는 데만 쓴다),
# cert: 찾은 증명서(색 1, 색 2, ...의 궤도 번호 목록).
CLASSES = {
    # Y = C3 x D10(위수 30), k = 5
    'C3xD10': {
        'Y': 30, 'k': 5,
        'sizes': [105, 210, 630, 630, 2520],
        'gap': [2, 2],   # [|N/H|, D]
        'gens': [
            ['0010', '0101', '1010', '0100'],
            ['0111', '1010', '1011', '0010'],
            ['0101', '1010', '0001', '0010'],
        ],
        'nh': [
            [0, 1, 3, 2, 4],
        ],
        'cert': [[3]],
    },
    # Y = S4(위수 24), k = 10
    'S4_k10': {
        'Y': 24, 'k': 10,
        'sizes': [21, 42, 84, 168, 168, 252, 336, 504, 504, 2016],
        'gap': [2, 2],   # [|N/H|, D]
        'gens': [
            ['0100', '1000', '1001', '0110'],
            ['0011', '1111', '0101', '1101'],
            ['0010', '0101', '1010', '0100'],
            ['0100', '1000', '0001', '0010'],
        ],
        'nh': [
            [0, 1, 2, 4, 3, 5, 6, 7, 8, 9],
        ],
        'cert': [[0, 4, 5]],
    },
    # Y = C2 x A4(위수 24), k = 10
    'C2xA4_k10': {
        'Y': 24, 'k': 10,
        'sizes': [21, 42, 84, 252, 252, 252, 336, 336, 504, 2016],
        'gap': [4, 2],   # [|N/H|, D]
        'gens': [
            ['0100', '1000', '1001', '0110'],
            ['0011', '1111', '0101', '1101'],
            ['0010', '0101', '1010', '0100'],
            ['0100', '1000', '0101', '1010'],
        ],
        'nh': [
            [0, 1, 2, 3, 5, 4, 6, 7, 8, 9],
            [0, 1, 2, 3, 4, 5, 7, 6, 8, 9],
        ],
        'cert': [[5, 7]],
    },
    # Y = A4(위수 12), k = 12
    'A4_k12': {
        'Y': 12, 'k': 12,
        'sizes': [21, 42, 84, 168, 168, 168, 168, 252, 252, 252, 504, 2016],
        'gap': [24, 3],   # [|N/H|, D]
        'gens': [
            ['0100', '1000', '1001', '0110'],
            ['0011', '1111', '0101', '1101'],
            ['0010', '0101', '1010', '0100'],
        ],
        'nh': [
            [0, 1, 2, 4, 5, 6, 3, 9, 8, 7, 10, 11],
            [0, 1, 2, 6, 3, 5, 4, 9, 7, 8, 10, 11],
        ],
        'cert': [[5, 9], [6]],
    },
    # Y = C7(위수 7), k = 11
    'C7_k11': {
        'Y': 7, 'k': 11,
        'sizes': [7, 49, 49, 168, 294, 294, 294, 294, 294, 1176, 1176],
        'gap': [3, 2],   # [|N/H|, D]
        'gens': [
            ['0001', '1110', '0011', '1011'],
        ],
        'nh': [
            [0, 1, 2, 3, 7, 5, 4, 6, 8, 9, 10],
        ],
        'cert': [[7]],
    },
    # 대조: Y = SigmaL(2,4) = S5(위수 120), k = 5(명제 SW의 손 증명과 맞춰 본다)
    'SigmaL24_k5': {
        'Y': 120, 'k': 5,
        'sizes': [105, 210, 420, 840, 2520],
        'gap': [1, 1],   # [|N/H|, D]
        'gens': [
            ['0111', '1010', '1011', '0010'],
            ['1100', '1000', '0111', '1010'],
            ['1100', '0100', '1011', '0101'],
        ],
        'nh': [],
        'cert': [[2]],
    },
    # 대조: Y = SL(2,4) = A5(위수 60), k = 6(D = 3이라 2색 증명서가 있으면 안 된다)
    'A5_k6': {
        'Y': 60, 'k': 6,
        'sizes': [105, 210, 420, 420, 420, 2520],
        'gap': [6, 3],   # [|N/H|, D]
        'gens': [
            ['0111', '1010', '1011', '0010'],
            ['1100', '1000', '0111', '1010'],
        ],
        'nh': [
            [0, 1, 4, 2, 3, 5],
            [0, 1, 2, 4, 3, 5],
            [0, 1, 3, 4, 2, 5],
            [0, 1, 4, 3, 2, 5],
        ],
        'cert': [[3], [4]],
    },
    # 대조: Y = Sp(4,2) = S6(위수 720), k = 4
    'S6_k4': {
        'Y': 720, 'k': 4,
        'sizes': [105, 630, 840, 2520],
        'gap': [1, 1],   # [|N/H|, D]
        'gens': [
            ['0111', '1010', '1011', '0010'],
            ['0100', '1100', '1001', '1111'],
            ['0100', '1000', '1001', '0110'],
        ],
        'nh': [],
        'cert': [[1]],
    },
}
B3 = [[[0, 1, 0], [0, 0, 1], [1, 0, 0]], [[1, 1, 0], [0, 1, 0], [0, 0, 1]]]   # GL(3,2)의 생성원 둘

def mat(rows):
    return [[int(ch) for ch in r] for r in rows]

def pack(M):          # 4 x 3 행렬 -> 12비트 정수(비트 3i+k가 M[i][k])
    v = 0
    for i in range(4):
        for k in range(3):
            if M[i][k]:
                v |= 1 << (3 * i + k)
    return v

def unpack(v):
    return [[(v >> (3 * i + k)) & 1 for k in range(3)] for i in range(4)]

def act_y(a, v):      # M -> a^T M
    M = unpack(v)
    N = [[0] * 3 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            if a[j][i]:
                for k in range(3):
                    N[i][k] ^= M[j][k]
    return pack(N)

def act_z(b, v):      # M -> M b
    M = unpack(v)
    N = [[0] * 3 for _ in range(4)]
    for i in range(4):
        for k in range(3):
            s = 0
            for j in range(3):
                s ^= M[i][j] & b[j][k]
            N[i][k] = s
    return pack(N)

def y_order(gens):    # Y의 위수: 4 x 4 행렬(행 비트열 네 개)들이 만드는 군을 닫아서 센다
    def mul(p, q):    # 행벡터 규약: (p q)의 i행 = p의 i행 x q
        r = []
        for row in p:
            acc = 0
            for j in range(4):
                if (row >> (3 - j)) & 1:
                    acc ^= q[j]
            r.append(acc)
        return tuple(r)
    gs = [tuple(int(''.join(map(str, row)), 2) for row in g) for g in gens]
    ident = (8, 4, 2, 1)
    seen = {ident}
    todo = [ident]
    while todo:
        x = todo.pop()
        for g in gs:
            y = mul(x, g)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return len(seen)

def h_orbits(gens):   # 0이 아닌 4095개 점 위의 H-궤도(크기, 최솟값 순으로 정렬)
    ya = [mat(g) for g in gens]
    seen = {}
    orbs = []
    for v in range(1, 1 << DIM):
        if v in seen:
            continue
        o = [v]
        seen[v] = len(orbs)
        todo = [v]
        while todo:
            x = todo.pop()
            for y in [act_y(a, x) for a in ya] + [act_z(b, x) for b in B3]:
                if y not in seen:
                    seen[y] = len(orbs)
                    o.append(y)
                    todo.append(y)
        orbs.append(sorted(o))
    orbs.sort(key=lambda o: (len(o), o[0]))
    return orbs

def rank12(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
            if len(basis) == DIM:
                return DIM
    return len(basis)

def structure_aut(classes):
    # classes: 점 집합(색 1, 색 2, ...)의 목록. 꼭짓점 = 점(색별) + 직선, 직선 = {a, b, a^b} (셋 다 합집합 S에 든 것). 반환: (점 수, 직선 수, |Aut|)
    S = sorted(v for c in classes for v in c)
    Sset = set(S)
    idx = {v: i for i, v in enumerate(S)}
    lines = []
    for ia in range(len(S)):
        a = S[ia]
        for ib in range(ia + 1, len(S)):
            b = S[ib]
            c = a ^ b
            if c > b and c in Sset:
                lines.append((a, b, c))
    n = len(S)
    adj = {i: [] for i in range(n + len(lines))}
    for j, (a, b, c) in enumerate(lines):
        for v in (a, b, c):
            adj[n + j].append(idx[v])
    cols = [set(idx[v] for v in c) for c in classes] + [set(range(n, n + len(lines)))]
    g = pynauty.Graph(n + len(lines), directed=False, adjacency_dict=adj, vertex_coloring=[c for c in cols if c])
    gens, g1, g2, orbs, norb = pynauty.autgrp(g)
    assert g2 == 0 and abs(g1 - round(g1)) < 1e-6, (g1, g2)
    return n, len(lines), round(g1)

def closure(gens, k):
    ident = tuple(range(k))
    seen = {ident}
    todo = [ident]
    while todo:
        x = todo.pop()
        for g in gens:
            y = tuple(g[x[i]] for i in range(k))
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen

def setup(name):
    C = CLASSES[name]
    orbs = h_orbits(C['gens'])
    sizes = [len(o) for o in orbs]
    assert sizes == C['sizes'], (name, sizes, C['sizes'])
    oy = y_order(C['gens'])
    assert oy == C['Y'], (name, oy, C['Y'])
    return C, orbs, oy * 168

def verify(name):
    C, orbs, oh = setup(name)
    print('검증 %s: |Y| = %d, |H| = %d, k = %d, 궤도 크기 %s (자료와 같다)' % (name, C['Y'], oh, len(orbs), C['sizes']))
    ncol = len(C['cert']) + 1
    classes = []
    used = set()
    for ci, ids in enumerate(C['cert']):
        assert not (set(ids) & used), name
        used |= set(ids)
        pts = [v for i in ids for v in orbs[i]]
        classes.append(pts)
        print('  색 %d = 궤도 번호 %s (점 %d개)' % (ci + 1, ids, len(pts)))
    S = [v for c in classes for v in c]
    r = rank12(S)
    n, nl, aut = structure_aut(classes)
    print('  쓴 색 %d개(색 0 포함), 색 1부터의 점 %d개, 계수 %d, 직선 %d개, |Aut| = %d, |H| = %d: %s' % (ncol, n, r, nl, aut, oh, '같다' if aut == oh else '다르다'))
    assert r == DIM and aut == oh, name
    nh, D = C['gap']
    lo = max(D, 2)
    print('  => Stab_G(chi) = H이므로 c <= %d. GAP 실행값(CSKIP): |N/H| = %d, D = %d, c >= max(D, 2) = %d이므로 %s'
          % (ncol, nh, D, lo, ('c = %d' % ncol) if lo == ncol else ('%d <= c <= %d' % (lo, ncol))))

def search(name, ncol, lim, use_filter, maxtry):
    C, orbs, oh = setup(name)
    k = len(orbs)
    nhg = [tuple(p) for p in C['nh']]
    nonid = [h for h in closure(nhg, k) if h != tuple(range(k))] if (use_filter and nhg) else []
    if use_filter:
        assert len(nonid) + 1 == C['gap'][0], (name, len(nonid) + 1, C['gap'][0])
    print('탐색 %s: |H| = %d, k = %d, 쓰는 색 %d개(색 0 포함), 색 1부터의 점 수 한도 %d, 거르기 %s'
          % (name, oh, k, ncol, lim, ('예(|N/H| = %d)' % (len(nonid) + 1)) if use_filter else '아니오'))
    cands = []
    before = [0]
    def rec(i, assign, tot):
        if tot > lim:
            return
        if i == k:
            ok = (1 in assign) if ncol == 2 else (1 in assign and 2 in assign and assign.index(1) < assign.index(2))
            if ok:
                before[0] += 1
                if not any(all(assign[h[j]] == assign[j] for j in range(k)) for h in nonid):
                    cands.append((tot, tuple(assign)))
            return
        for c in range(ncol):
            rec(i + 1, assign + [c], tot + (len(orbs[i]) if c else 0))
    rec(0, [], 0)
    cands.sort()
    print('  색칠 후보: 거르기 전 %d개, 거른 뒤 %d개(점 수 순으로 시험)' % (before[0], len(cands)))
    tried = 0
    found = None
    for tot, assign in cands:
        classes = [[v for i in range(k) if assign[i] == c for v in orbs[i]] for c in range(1, ncol)]
        if rank12([v for c in classes for v in c]) < DIM:
            continue
        tried += 1
        n, nl, aut = structure_aut(classes)
        ids = [[i for i in range(k) if assign[i] == c] for c in range(1, ncol)]
        print('  색 1부터의 궤도 %s: 점 %d, 직선 %d, |Aut| = %d, |H| = %d%s' % (ids, n, nl, aut, oh, ': 같다' if aut == oh else ''))
        if aut == oh:
            found = ids
            break
        if tried >= maxtry:
            print('  시도 한도 %d에 닿아 멈춘다' % maxtry)
            break
    if found:
        print('  증명서 찾음: 색 1부터의 궤도 %s => Stab_G(chi) = H, c <= %d' % (found, ncol))
    else:
        print('  증명서 못 찾음(계수 12인 후보 %d개를 시험)' % tried)

def main():
    args = sys.argv[1:]
    if not args or args[0] == '검증':
        for name in CLASSES:
            if CLASSES[name].get('cert'):
                verify(name)
    elif args[0] == '탐색':
        name, ncol = args[1], int(args[2])
        lim = int(args[3]) if len(args) > 3 else 1000
        use_filter = (args[4] != '아니오') if len(args) > 4 else True
        maxtry = int(args[5]) if len(args) > 5 else 3000
        search(name, ncol, lim, use_filter, maxtry)
    else:
        print('사용법: python3 -I scripts/check_linear_yz_nauty.py [검증 | 탐색 <류> <색 수> [점 수 한도 [거르기(예/아니오) [시도 한도]]]]')

if __name__ == '__main__':
    main()
