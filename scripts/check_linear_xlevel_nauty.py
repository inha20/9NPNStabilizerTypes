#!/usr/bin/env python3
# scripts/check_linear_xlevel_nauty.py (Claude가 쓴 코드이고 저자 검토 전이다)
#
# scripts/check_linear_xlevel.py가 --dump로 쓴 색칠 증명서를 pynauty로 다시 검산한다(노트 3절 (23)의 (14)).
# scripts/check_linear_xlevel_direct.g가 G = GL(m w, 2) 안의 안정자군 위수를 GAP으로 직접 세는 것과 독립인 점검이고 몇 초 안에 끝난다.
#
# 방법. V = X (x) W = F_2^(m w)의 점 t(0이 아닌 벡터)를 열공간 col(t) <= X의 Y-궤도의 색으로 칠한다(증명서의 색칠 chi).
#   색 하나(제외색)를 골라 그 색 부류를 뺀 점집합을 S라 하고 S가 V를 생성하도록 제외색을 고른다(가능한 것 가운데 S가 가장 작은 것).
#   Stab_G(chi)의 원소는 색 부류마다 제자리에 두므로 S를 지키고, S 안의 직선 {a, b, a + b}(세 점이 모두 S의 점)을 직선으로 보낸다.
#   S가 V를 생성하므로 g는 S 위의 작용으로 정해진다. 그래서 Stab_G(chi)에서 "색칠된 점-직선 구조"(점 S, 직선, 점의 색)의 자기동형군 Aut로 가는 사상은 단사이다.
#   H <= Stab_G(chi)이므로 |H| <= |Stab_G(chi)| <= |Aut|이다. |Aut| = |H|이면 Stab_G(chi) = H이고 증명서가 G 안에서 선다.
#   |Aut| > |H|이면 이 방법으로는 알 수 없다(구조의 자기동형 가운데 선형이 아닌 것이 있을 수 있다; GAP의 직접 검산이 판정한다).
#   |Aut| < |H|는 일어날 수 없고, 일어나면 코드나 입력이 잘못된 것이다(줄에 "오류"를 적는다).
#   |H| = |Y| |GL(w,2)|이다(|Y|는 내보낸 파일의 닫힘의 위수; F_2 위에서 GL(X) (x) GL(W)는 GL(X) x GL(W)와 같다).
#   같은 방법을 scripts/check_linear_yz_nauty.py가 b = 12의 몇 류에 썼다.
# 점이 2^(m w) - 1개이고 직선 수가 커지므로 m w <= 10에서만 쓴다(그보다 크면 멈춘다).
#
# 입력: 내보낸 파일(scripts/export_linear_u_orbits.g의 출력), 덤프 파일(python3 -I scripts/check_linear_xlevel.py run <내보낸 파일> <m> <2^w> --dump <덤프 파일>),
#   m, w, 선택으로 류 번호들(쉼표로 이음; 없으면 덤프에 있는 모든 류). 내보내기의 MCAP은 check_linear_xlevel.py와 같게 min(m, w)(w >= m이면 m)이다.
# 출력 줄: NAUTY 류 <번호> |Y|=<닫힘의 위수> 색 <색 수> 점 <|S|> 직선 <수> |Aut|=<위수> |H|=<위수> <판정>
#   판정은 "같다"(Stab_G(chi) = H), "크다"(모름) 또는 "오류"이다. 끝 줄은 세 판정의 류 수를 센다. 위수가 10^15 이상이면 근삿값으로 적는다(그런 류는 "크다"이다).
# 사용법: python3 -I scripts/check_linear_xlevel_nauty.py <내보낸 파일> <덤프 파일> <m> <w> [<류 번호>,<류 번호>,...]   (pynauty가 필요하다: pip install pynauty)
import ast
import itertools
import re
import sys

import pynauty


def load_export(path):
    veccode = {}
    subs = {}
    ycl = {}
    for line in open(path, encoding="utf-8"):
        line = line.strip()
        if line.startswith("VEC "):
            _, i, c = line.split()
            veccode[int(i)] = int(c)
        elif line.startswith("SUB "):
            parts = line.split(None, 3)
            subs[int(parts[1])] = (int(parts[2]), ast.literal_eval(re.sub(r"\s+", "", parts[3])))
        else:
            mt = re.match(r"CLASS (\d+) \|Y\|=(\d+)", line)
            if mt:
                ycl[int(mt[1])] = int(mt[2])
    return veccode, subs, ycl


def load_dump(path):
    txt = open(path, encoding="utf-8").read()
    txt = txt[txt.index("["):].rstrip().rstrip(";")
    return ast.literal_eval(txt)


def rank_f2(vecs):
    basis = []
    for v in vecs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def order_text(g1, g2):
    order = g1 * 10.0 ** g2
    return int(round(order)) if order < 1e15 else "%.3e" % order


def check_class(m, w, ent, veccode, subs, ycl, sub_of):
    cid, ncol, colour_of_orbit, kind, orbits = ent
    n = m * w
    subcol = {}
    for o, c in zip(orbits, colour_of_orbit):
        for s in o:
            subcol[s] = c
    pts = {}
    for cs in itertools.product(range(1 << m), repeat=w):
        if not any(cs):
            continue
        span = {0}
        for c in cs:
            span |= {s ^ c for s in span}
        code = 0
        for j, c in enumerate(cs):
            code |= c << (m * j)
        pts[code] = subcol[sub_of[frozenset(span)]]
    colours = sorted(set(pts.values()))
    best = None
    for ex in colours:
        S = sorted(p for p, cc in pts.items() if cc != ex)
        if rank_f2(S) == n and (best is None or len(S) < len(best[1])):
            best = (ex, S)
    if best is None:
        return "NAUTY 류 %d |Y|=%d 색 %d: 제외색을 뺀 점집합이 V를 생성하지 못해 건너뜀" % (cid, ycl[cid], ncol), None
    ex, S = best
    Sset = set(S)
    idx = {p: i for i, p in enumerate(S)}
    lines = []
    for a in S:
        for b in S:
            if a < b:
                c = a ^ b
                if c > b and c in Sset:
                    lines.append((a, b, c))
    nv = len(S) + len(lines)
    adj = {i: [] for i in range(nv)}
    for li, tri in enumerate(lines):
        for p in tri:
            adj[idx[p]].append(len(S) + li)
    g = pynauty.Graph(nv, directed=False, adjacency_dict=adj)
    parts = [set(idx[p] for p in S if pts[p] == c) for c in colours if c != ex]
    parts.append(set(range(len(S), nv)))
    g.set_vertex_coloring(parts)
    _, g1, g2, _, _ = pynauty.autgrp(g)
    hord = ycl[cid] * glw(w)
    if g2 == 0 and int(round(g1)) == hord:
        verdict = "같다"
    elif g2 == 0 and int(round(g1)) < hord:
        verdict = "오류"
    else:
        verdict = "크다"
    line = "NAUTY 류 %d |Y|=%d 색 %d 점 %d 직선 %d |Aut|=%s |H|=%d %s" % (
        cid, ycl[cid], ncol, len(S), len(lines), order_text(g1, g2), hord, verdict)
    return line, verdict


def glw(w):
    r = 1
    for i in range(w):
        r *= (1 << w) - (1 << i)
    return r


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__ if __doc__ else "사용법은 파일 머리말을 본다")
    export, dump, m, w = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    only = set(int(x) for x in sys.argv[5].split(",")) if len(sys.argv) > 5 else None
    if m * w > 10:
        sys.exit("m w <= 10에서만 쓴다")
    veccode, subs, ycl = load_export(export)
    sub_of = {frozenset([0] + [veccode[v] for v in vs]): idx for idx, (dim, vs) in subs.items()}
    cols = load_dump(dump)
    tally = {"같다": 0, "크다": 0, "오류": 0}
    skipped = 0
    for ent in cols:
        if only is not None and ent[0] not in only:
            continue
        line, verdict = check_class(m, w, ent, veccode, subs, ycl, sub_of)
        print(line, flush=True)
        if verdict is None:
            skipped += 1
        else:
            tally[verdict] += 1
    print("NAUTY 끝: |Aut| = |H|인 류(증명서가 선다) %d개, |Aut| > |H|인 류(모름) %d개, |Aut| < |H|인 류(오류) %d개, 건너뜀 %d개"
          % (tally["같다"], tally["크다"], tally["오류"], skipped))


if __name__ == "__main__":
    main()
