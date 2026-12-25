#!/usr/bin/env python3
"""
extract_absent_types.py
=======================
닫혔지만 안 나타나는 군 H <= B_n 의 "유형"(A_mu, K)을 n = 2..7 의 변수를 모두 쓰는 류 전부에서 뽑는다.
(노트 `2026-11-12_stabilizer_types.md` 3절의 평행이동 부분으로 줄이기와 정리 E.)

  T = H ∩ Z_2^n, m = n - dim T, 열 h_i ∈ F_2^m, mu(v) = #{i : h_i = v}.
  A_mu = {A ∈ GL(m,2) : mu∘A = mu}  (mu 의 수준집합 분할을 보존하는 선형 변환 전체).
  K = H 가 F_2^m 위에 하는 아핀 작용의 상, K ≤ Γ_mu = F_2^m ⋊ A_mu, K ∩ F_2^m = 1.
  닫힘과 나타남은 (A_mu, K) 에만 의존한다(정리 E). 같은 유형이 mu 의 값 배정을 바꿔 여러 n 에서 되풀이된다.

이 스크립트는 류마다 다음을 계산한다.
  - |A_mu| 와 A_mu 의 0 아닌 벡터 위 궤도 크기 (pynauty: 0 아닌 점 2^m-1 개와 직선(삼중쌍) 정점을 두고
    mu 값으로 점을 칠한 그래프의 자기동형군. 점 순열이 직선을 보존하면 선형이므로 이 군이 A_mu 이다).
  - |K|, k = K 의 궤도 수, K 의 궤도 크기 (analyze_absent_reduction.analyse_class 의 아핀 순열 kperms).
  - 불변량 키 (m, |A_mu|, A 궤도 크기, |K|, k, K 궤도 크기). **같은 키여도 같은 유형이라는 보장은 없다**(불변량일 뿐).
    다른 키는 확실히 다른 유형이다. 그래서 "서로 다른 유형의 수"는 아래 개수가 하한이다.
  - 점검: |K| 가 |A_mu| 를 나눈다 (K ≅ K 의 선형 부분 ≤ A_mu).
그리고 (n, m) 별, 키별 개수, 키가 처음 나온 n 을 낸다.

사용: python3 -I scripts/extract_absent_types.py --pipe 작업폴더 --n7 notes/stabilizer_types_n7_closed_absent.tsv
      (작업폴더 = scripts/run_bn_class_pipeline.sh 의 작업 폴더. classes_n2.tsv .. classes_n6.tsv 가 있다)
      pynauty 가 필요하다. 시간은 수십 초.

2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pynauty

from bn_class_io import read_rows
from np_cegar import Cube
from analyze_absent_reduction import analyse_class


def orbit_sizes_of_perms(perms, npts):
    parent = list(range(npts))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for g in perms:
        for x in range(npts):
            a, b = find(x), find(int(g[x]))
            if a != b:
                parent[a] = b
    cnt = Counter(find(x) for x in range(npts))
    return tuple(sorted(cnt.values()))


def a_mu_data(m, cols):
    """mu 의 수준집합을 보존하는 GL(m,2) 의 부분군 A_mu 의 위수와 0 아닌 벡터 위 궤도 크기."""
    d = (1 << m) - 1
    mult = Counter(cols)
    val = [mult.get(v, 0) for v in range(1, d + 1)]          # 점 v (1..d) 의 mu 값
    lines = [(a, b, a ^ b) for a in range(1, d + 1) for b in range(a + 1, d + 1) if (a ^ b) > b]
    nv = d + len(lines)
    adj = {i: [] for i in range(nv)}
    for t, (a, b, c) in enumerate(lines):
        for p in (a, b, c):
            adj[d + t].append(p - 1)
    classes = defaultdict(set)
    for v in range(1, d + 1):
        classes[val[v - 1]].add(v - 1)
    coloring = [classes[x] for x in sorted(classes)] + [set(range(d, nv))]
    g = pynauty.Graph(nv, directed=False, adjacency_dict=adj, vertex_coloring=coloring)
    gens, g1, g2, orbits, norb = pynauty.autgrp(g)
    order = int(round(g1 * (10.0 ** g2)))
    cnt = Counter(orbits[:d])
    return order, tuple(sorted(cnt.values())), val


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipe", required=True)
    ap.add_argument("--n7", required=True)
    ap.add_argument("--nmax", type=int, default=7)
    ap.add_argument("--list", action="store_true", help="m >= 5 인 류를 한 줄씩 낸다")
    args = ap.parse_args()
    keys_first = {}                    # 키 -> 처음 나온 n
    keys_count = defaultdict(Counter)  # 키 -> {n: 류 수}
    per_nm = defaultdict(Counter)      # n -> {m: 류 수}
    bad = 0
    tot = 0
    for n in range(2, args.nmax + 1):
        path = os.path.join(args.pipe, "classes_n%d.tsv" % n) if n <= 6 else args.n7
        cube = Cube(n)
        for (j, order, k, status, ng, vals, line) in read_rows(path):
            if status != "absent":
                continue
            r = analyse_class(cube, n, order, k, ng, vals)
            if not r["essential"]:
                continue
            tot += 1
            m = r["m"]
            Aord, Asizes, val = a_mu_data(m, r["cols"])
            Ksizes = orbit_sizes_of_perms(r["kperms"], 1 << m)
            Kord = r["K"]
            if Aord % Kord != 0:
                bad += 1
                print("  |K| 가 |A_mu| 를 나누지 않음: n=%d j=%d m=%d |A|=%d |K|=%d" % (n, j, m, Aord, Kord))
            key = (m, Aord, Asizes, Kord, k, Ksizes)
            if key not in keys_first:
                keys_first[key] = n
            keys_count[key][n] += 1
            per_nm[n][m] += 1
            if args.list and m >= 5:
                print("  n=%d j=%d m=%d |A_mu|=%d A궤도=%s |K|=%d k=%d K궤도=%s |Pi_T|=%d mu값(0 아닌)=%s"
                      % (n, j, m, Aord, list(Asizes), Kord, k, list(Ksizes), r["pi_order"],
                         sorted([x for x in val if x > 0], reverse=True)))
    print("변수를 모두 쓰는 안 나타나는 류 %d개 (n=2..%d), |K| | |A_mu| 점검 어긋남 %d개" % (tot, args.nmax, bad))
    print("(n, m) 별 류 수:")
    for n in range(2, args.nmax + 1):
        print("  n=%d: %s" % (n, dict(sorted(per_nm[n].items()))))
    print("불변량 키 = (m, |A_mu|, A 궤도, |K|, k, K 궤도): 서로 다른 키 %d개 (유형 수의 하한)" % len(keys_first))
    newcnt = Counter(keys_first.values())
    print("n 별로 처음 나온 키 수:", dict(sorted(newcnt.items())))
    print("m 별 서로 다른 키 수:", dict(sorted(Counter(k[0] for k in keys_first).items())))
    print("키마다 (류 수가 n 별로):")
    for key in sorted(keys_first, key=lambda k: (k[0], k[1], k[3], k[4], k[2], k[5])):
        m, Aord, Asizes, Kord, k, Ksizes = key
        print("  m=%d |A|=%-5d A궤도=%-34s |K|=%-3d k=%-3d K궤도=%-40s 첫 n=%d  류 수 %s"
              % (m, Aord, str(list(Asizes)), Kord, k, str(list(Ksizes)), keys_first[key],
                 dict(sorted(keys_count[key].items()))))


if __name__ == "__main__":
    main()
