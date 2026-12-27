# scripts/check_linear_dep_aut.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (11): H = GammaL(r, q) (x) GL(2,2) <= GL(4 r e, 2)(q = 2^e, V = X (+) X, X = F_q^r)에서 집합
#   dep = {(x, lam x) : x != 0, lam in F_q \ F_2}
# 의 GL(V) 안 집합 안정자군을 위수로 가린다(F_q의 원소 lam은 e비트 정수로 쓰고 F_4는 x^2 + x + 1, F_8은 x^3 + x + 1로 곱한다).
# 방법: dep은 V를 생성하므로 GL(V)의 원소는 dep 위의 작용으로 정해진다. 선형 사상은 dep 안에 든 세 점 u, v, u + v(선)를 선으로 보내므로
#   Stab_GL(V)(dep)은 점 = dep의 원소, 선 = dep 안에 든 {u, v, u + v}인 점-선 구조의 자기동형군에 단사로 들어간다. 곧 |Stab| <= |Aut(구조)|이고 H <= Stab이다.
#   |Aut(구조)| = |H|이면 Stab = H이다. 그러면 dep과 나머지의 2색칠의 GL(V) 안 안정화군이 정확히 H이므로 c_lin(H) = 2이다(H는 나타나는 유형이다).
#   |Aut(구조)| > |H|이면 이 방법은 Stab <= Aut만 말하므로 아무것도 정하지 못한다(q = 4가 그렇다: dep이 부분공간 둘의 합집합이라 Aut가 GL(A_1) x GL(A_2)를 품는다; 그때는 scripts/check_linear_f4_family.g가 집합 안정자군을 직접 센다).
#   같은 방법으로 Seg = {(x,0), (0,x), (x,x)}의 구조의 자기동형군 위수도 센다. |GL(r e, 2)| * 6과 같으면 Stab_GL(V)(Seg)가 그 값(보조정리 TS (i)의 T)임을 독립으로 확인한 것이다.
#   |Aut(구조)|는 pynauty(nauty의 밀집 그래프 표현)로 센다. 그래프의 꼭짓점은 점과 선이고 두 종류를 다른 색으로 둔다. pynauty는 위수를 부동소수로 돌려주므로 약 10^15보다 큰 값은 마지막 자리가 정확하지 않을 수 있다(q = 4의 값은 GAP과 맞았다).
# 한계: 밀집 표현은 꼭짓점 수의 제곱 비트가 든다. (e, r) = (3, 3)은 dep이 점 3066개, 선 270830개(꼭짓점 273896개)라 9e9바이트쯤 필요해 8 GB 컴퓨터에서 하지 못했다(인자 3 3으로 10분 넘게 돌려도 끝나지 않아 멈췄다). (e, r) = (4, 2) 등도 같은 어려움이 있다.
# 쓰는 법(저장소 맨 위 폴더): python3 -I scripts/check_linear_dep_aut.py [e r]... (인자가 없으면 (e, r) = (2, 2), (2, 3), (3, 2)). pynauty가 필요하다.
import sys
import itertools
import pynauty

MOD = {2: 0b111, 3: 0b1011}  # F_4: x^2 + x + 1, F_8: x^3 + x + 1


def gf_mul(a, b, e):
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if a >> e & 1:
            a ^= MOD[e]
    return r


def gl_order(n, q):
    o = 1
    for i in range(n):
        o *= q ** n - q ** i
    return o


def structure_aut(S):
    Sset = set(S)
    idx = {v: i for i, v in enumerate(S)}
    lines = set()
    for a, b in itertools.combinations(S, 2):
        c = a ^ b
        if c in Sset:
            lines.add(tuple(sorted((a, b, c))))
    lines = sorted(lines)
    n = len(S)
    adj = {i: [] for i in range(n + len(lines))}
    for j, (a, b, c) in enumerate(lines):
        for v in (a, b, c):
            adj[n + j].append(idx[v])
    g = pynauty.Graph(n + len(lines), directed=False, adjacency_dict=adj,
                      vertex_coloring=[set(range(n)), set(range(n, n + len(lines)))])
    gens, g1, g2, orbs, norb = pynauty.autgrp(g)
    return n, len(lines), round(g1 * 10 ** g2), len(set(orbs[:n]))


def run(e, r):
    q = 2 ** e
    m = r * e  # X = F_q^r의 F_2 차원
    # X의 원소 = 길이 r의 튜플(각 성분 e비트); 벡터 (x, y)는 x를 아래 m비트, y를 위 m비트에 이어 붙인 정수이다
    X = []
    for t in itertools.product(range(q), repeat=r):
        v = 0
        for i, c in enumerate(t):
            v |= c << (e * i)
        X.append((t, v))

    def scal(lam, t):
        v = 0
        for i, c in enumerate(t):
            v |= gf_mul(lam, c, e) << (e * i)
        return v

    seg, dep = [], []
    for t, v in X:
        if v == 0:
            continue
        seg += [v, v << m, v | (v << m)]
        for lam in range(2, q):  # F_q의 F_2 밖의 원소(0, 1이 아닌 것)
            dep.append(v | (scal(lam, t) << m))
    orderH = gl_order(r, q) * e * 6
    nS, lS, aS, oS = structure_aut(seg)
    nD, lD, aD, oD = structure_aut(dep)
    print("DEP q = %d, r = %d (b = %d): |H| = |GammaL(%d,%d)| * 6 = %d" % (q, r, 2 * m, r, q, orderH))
    print("DEP   Seg: 점 %d개, 선 %d개, |Aut(구조)| = %d, |GL(%d,2)| * 6 = %d, 같은가: %s, 점의 궤도 수 %d" % (nS, lS, aS, m, gl_order(m, 2) * 6, aS == gl_order(m, 2) * 6, oS))
    print("DEP   dep: 점 %d개, 선 %d개, |Aut(구조)| = %d, 점의 궤도 수 %d" % (nD, lD, aD, oD))
    if aD == orderH:
        print("DEP   |Aut(구조)| = |H|이므로 Stab_GL(V)(dep) = H이다: dep과 나머지를 두 색으로 칠하면 안정화군이 H이고 c_lin = 2(나타나는 유형)이다.")
    else:
        print("DEP   |Aut(구조)| / |H| = %.6g > 1: 이 방법만으로는 Stab = H를 보이지 못한다(Stab <= Aut만 준다)." % (aD / orderH))


if __name__ == "__main__":
    args = [int(x) for x in sys.argv[1:]]
    cases = [(2, 2), (2, 3), (3, 2)] if not args else list(zip(args[0::2], args[1::2]))
    for e, r in cases:
        run(e, r)
