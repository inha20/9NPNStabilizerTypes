# (Claude가 쓴 코드이고 저자 검토 전이다) 노트 3절 (23)의 (13): H = SigmaL(2,4) (x) GL(3,2) <= GL(12,2)의 G 안 안정화군 계산에 쓰는 배치 점검.
# X = F_4^2 = F_2^4, W = F_2^3, V = X (x) W = F_2^12. P1 = F_4 행렬식이 1인 F_2-평면 {x, y, x+y}(10개).
# U2 = P1의 평면 P마다 P (x) W의 영 아닌 원소들의 합집합(525점 = Seg 105점 + 계수 2 텐서 420점).
# 점검 1: 점마다 P1의 평면이 정확히 둘 지나고, "점을 공유한다"로 이은 그래프가 3-정칙이고 연결이며 자기동형군 위수가 120이다(페테르센 그래프).
# 점검 2: U2 안에 든(영벡터를 더하면 닫힌) 6차원 부분공간은 A_P = P (x) W(10개)뿐이다. 그러면 Stab_G(U2)는 A_P들의 집합을 보존하고,
#   A_P 둘의 교차는 평면이 점을 공유하면 3차원, 아니면 0이므로 Stab_G(U2)가 A_P들에 일으키는 치환은 위 그래프의 자기동형군 위수(120) 이하이다.
#   모든 A_P를 제자리에 두는 원소는 손으로 보인 대로 1 (x) phi (phi는 GL(W)) 꼴이므로(노트 (13)의 증명) 위수가 168 이하이다.
#   따라서 |Stab_G(U2)| <= 120 * 168 = |H|이고 Stab_G(U2) = H이다.
# 실행(저장소 맨 위 폴더): python3 -I scripts/check_linear_w3_petersen.py (몇 초에서 몇십 초)
import sys, itertools
WD = int(sys.argv[1]) if len(sys.argv) > 1 else 3   # W의 차원(기본 3; 2로 주면 W = F_2^2의 같은 배치를 센다)

def f4mul(p, q):
    a, b = p; c, d = q   # (a + b w)(c + d w), w^2 = w + 1
    return ((a & c) ^ (b & d), (a & d) ^ (b & c) ^ (b & d))

def f4det(x, y):
    p = f4mul(x[0], y[1]); q = f4mul(x[1], y[0])
    return (p[0] ^ q[0], p[1] ^ q[1])

F4 = [(a, b) for a in (0, 1) for b in (0, 1)]
Xvecs = [(p, q) for p in F4 for q in F4 if (p, q) != ((0, 0), (0, 0))]

def xbits(x):   # 좌표 (a1, b1, a2, b2)를 비트 0, 1, 2, 3으로
    return x[0][0] | (x[0][1] << 1) | (x[1][0] << 2) | (x[1][1] << 3)

planes = set()
for x in Xvecs:
    for y in Xvecs:
        if xbits(x) < xbits(y):
            s = xbits(x) ^ xbits(y)
            if s > xbits(y) and f4det(x, y) == (1, 0):
                planes.add(tuple(sorted((xbits(x), xbits(y), s))))
planes = sorted(planes)
print('PET 행렬식 1인 평면 수', len(planes))
cover = {}
for P in planes:
    for xb in P:
        cover[xb] = cover.get(xb, 0) + 1
print('PET 점마다 지나는 평면 수의 분포', sorted(set(cover.values())), '(점', len(cover), '개)')
n = len(planes)
adj = [[j for j in range(n) if j != i and set(planes[i]) & set(planes[j])] for i in range(n)]
print('PET 그래프: 꼭짓점', n, '차수', sorted(set(len(a) for a in adj)), '변', sum(len(a) for a in adj) // 2)
seen = {0}
stack = [0]
while stack:
    i = stack.pop()
    for j in adj[i]:
        if j not in seen:
            seen.add(j)
            stack.append(j)
print('PET 그래프는', '연결이다' if len(seen) == n else '연결이 아니다', '(0번에서 닿는 꼭짓점', len(seen), '개)')

def count_aut(adj):
    n = len(adj)
    A = [set(a) for a in adj]
    cnt = 0
    img = [None] * n
    used = [False] * n
    def rec(i):
        nonlocal cnt
        if i == n:
            cnt += 1
            return
        for t in range(n):
            if used[t]: continue
            ok = True
            for j in range(i):
                if (j in A[i]) != (img[j] in A[t]):
                    ok = False; break
            if ok:
                img[i] = t; used[t] = True
                rec(i + 1)
                used[t] = False
    rec(0)
    return cnt
print('PET 그래프의 자기동형군 위수', count_aut(adj), '(페테르센 그래프이면 120)')

def tens(xb, wb):   # x (x) w의 4 * WD비트 부호
    r = 0
    for i in range(4):
        if (xb >> i) & 1:
            for j in range(WD):
                if (wb >> j) & 1:
                    r ^= 1 << (WD * i + j)
    return r

def span_of(vs):
    S = {0}
    for v in vs:
        S |= {s ^ v for s in S}
    return S

A = []
for P in planes:
    S = span_of([tens(xb, 1 << j) for xb in P[:2] for j in range(WD)])
    assert len(S) == 4 ** WD
    A.append(S)
U2 = set()
for S in A:
    U2 |= (S - {0})
print('PET W의 차원', WD, ' |U2| =', len(U2), '(WD = 3이면 105 + 420 = 525)')
U2l = sorted(U2)
found = {}
def candidates(S):
    return [v for v in U2l if v not in S and all((v ^ s) in U2 for s in S if s)]
def grow(S, dim):
    key = frozenset(S)
    if key in found:
        return
    found[key] = dim
    if dim >= 2 * WD + 1:
        return
    for v in candidates(S):
        grow(S | {s ^ v for s in S}, dim + 1)
sys.setrecursionlimit(10000)
for u in U2l:
    grow({0, u}, 1)
bydim = {}
for k, d in found.items():
    bydim[d] = bydim.get(d, 0) + 1
print('PET U2 안에 든 부분공간의 수(차원별)', dict(sorted(bydim.items())))
Aset = set(frozenset(S) for S in A)
top = [k for k, d in found.items() if d == 2 * WD]
print('PET', 2 * WD, '차원 부분공간', len(top), '개 중 A_P', sum(1 for k in top if k in Aset), '개;', 2 * WD + 1, '차원 이상', sum(1 for d in found.values() if d >= 2 * WD + 1), '개')
