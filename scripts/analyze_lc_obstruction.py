#!/usr/bin/env python3
r"""
analyze_lc_obstruction.py
=========================
국소 덮개 Delta (노트 3절 "일반 n (7)"의 명제 H)가 군론으로 무엇인지 본다.

배경. K-궤도의 집합 O (k 개)의 부분집합 Delta 에 대해
  S_Delta = { gamma in Gamma : gamma 가 Delta 밖의 K-궤도를 하나하나 제자리에 보낸다 }  (K 를 포함하는 부분군),
  X_Delta = (S_Delta 와 N_Gamma(K) 의 교집합) / K = N~ 에서 O 위의 Delta 밖의 점을 모두 고정하는 원소들의 군(Delta 위에 충실하게 작용).
Delta 가 국소 덮개라는 것은 Delta 위의 모든 2-색칠이 S_Delta 의 K 밖의 원소에 고정된다는 것이다.
N 쪽만 쓰면(lc_N) "X_Delta 가 Delta 위에 정칙 부분집합을 갖지 않는다"와 같다(자명하지 않은 원소가 모든 부분집합을 고정하는 것과 같다).
이 스크립트는 scripts/compare_c_distinguishing.py --save 가 만든 분할 자료와 같은 덤프에서
  - lc 와 lc_N 이 되는 크기의 Delta 를 전부 모으고(분할 지지집합의 합집합 가운데 덮개인 것),
  - 유형마다 첫 번째 Delta 에서 |S_Delta|, |S_Delta ∩ N|, |X_Delta|, X_Delta 의 Delta 위 궤도 길이를 센다(점검: |S_Delta ∩ N| = |K| |X_Delta|),
  - D >= 3 인 유형은 X_Delta 의 생성원을 GAP 입력(--gap-out)으로 내보낸다. scripts/name_lc_obstruction.g 가 이 군의 이름과 성질을 센다.
  - --names 로 GAP 출력을 주면 (lc_N, 군 이름, Delta 위 궤도) 별 개수 표를 만든다.
  - --cover-iso-out 파일.g 를 주면 D >= 3 이고 N 쪽 최소 덮개가 둘 이상인 유형마다 모든 최소 덮개의 X_Delta 생성원을 내보낸다.
    scripts/check_cover_isomorphism.g 가 이 군들이 점 위 순열군으로 서로 켤레인지(안 되면 군으로 동형인지) 가린다(기본 출력의 "(|X|, 궤도 길이)가 같음"을 동형으로 올리는 점검).

사용:
  python3 -I scripts/analyze_lc_obstruction.py --dump notes/dump_absent_types_output.txt.gz --parts notes/compare_c_distinguishing_parts.jsonl.gz --gap-out 파일.g
  gap -q -o 4g scripts/name_lc_obstruction.g (파일.g 를 읽는다)  →  GAP 출력
  python3 -I scripts/analyze_lc_obstruction.py --dump ... --parts ... --names GAP출력.txt   (표를 보탠다)
출력: 유형마다 O 줄과 끝에 요약.
  O m ci |A| kk |K| k [K-궤도 크기] 2군 D c lc lc_N 최소덮개수 N최소덮개수 |Delta| [Delta 의 K-궤도 크기] |S_Delta| |S_Delta∩N| |X| [X 의 Delta 위 궤도 길이] 안의분할수 안의N분할수
  (lc_N 이 없으면 '-', 그때 |X| 칸은 lc 의 첫 Delta 에서 센 값이다.)
2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import gzip
import importlib.util
import json
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cmpm = _load("compare_c_distinguishing")
lcn = _load("analyze_lc_normalizer")


def popcount(x):
    return bin(x).count("1")


def all_min_covers(k, parts):
    """분할 목록 parts 에서 국소 덮개인 Delta 의 최소 크기와 그 크기의 Delta(비트마스크) 전부. 없으면 (None, [])."""
    sup = [lcn.support_mask(p) for p in parts]
    distinct = sorted(set(sup), key=lambda x: (popcount(x), x))
    if not distinct:
        return None, []
    for cap in sorted({min(c, k) for c in (4, 6, 8, 12, 16, k)}):
        seen = {x for x in distinct if popcount(x) <= cap}
        queue = list(seen)
        while queue:
            dm = queue.pop()
            for x in distinct:
                u = dm | x
                if u != dm and u not in seen and popcount(u) <= cap:
                    seen.add(u)
                    queue.append(u)
        best, found = None, []
        for dm in sorted(seen, key=lambda x: (popcount(x), x)):
            size = popcount(dm)
            if best is not None and size > best:
                break
            inside = [p for p, x in zip(parts, sup) if (x & ~dm) == 0]
            if not inside:
                continue
            nodes = [o for o in range(k) if (dm >> o) & 1]
            if not lcn.two_colorable(inside, nodes):
                best = size
                found.append(dm)
        if best is not None:
            return best, found
    return None, []


def build_type(t):
    """Gamma 의 원소(E), K-궤도 표지(lab), 대표점(reps), N 에 속하는지(inN), N~ 의 O 위 순열(Ntil)."""
    m = t["m"]
    n = 2 ** m
    E = cmpm.closure([[v - 1 for v in g] for g in t["ggens"]], n)
    Kel = cmpm.closure([[v - 1 for v in g] for g in t["kgens"]], n)
    assert E.shape[0] == n * t["A"] and Kel.shape[0] == t["Ksz"]
    rep = Kel.min(axis=0)
    reps = sorted(set(int(v) for v in rep))
    idx = {r: i for i, r in enumerate(reps)}
    lab = np.array([idx[int(rep[x])] for x in range(n)], dtype=np.int64)
    k = len(reps)
    Kkeys = cmpm.pack_keys(Kel)
    Einv = np.argsort(E, axis=1).astype(np.uint8)
    inN = np.ones(E.shape[0], dtype=bool)
    for kg in t["kgens"]:
        kg = np.array(kg, dtype=np.uint8) - 1
        kk = kg[Einv]
        conj = np.take_along_axis(E, kk.astype(np.int64), axis=1)
        inN &= np.isin(cmpm.pack_keys(conj), Kkeys)
    Ntil = np.unique(lab[E[inN][:, reps]], axis=0)
    assert Ntil.shape[0] * t["Ksz"] == int(inN.sum())
    return E, lab, reps, k, inN, Ntil


def x_group(Ntil, k, dm):
    """Delta 밖의 K-궤도를 모두 고정하는 N~ 의 원소들을 Delta 위의 순열(0..d-1)로. (nodes, 행렬)."""
    nodes = [o for o in range(k) if (dm >> o) & 1]
    out = [o for o in range(k) if not (dm >> o) & 1]
    rows = Ntil
    if out:
        rows = Ntil[(Ntil[:, out] == np.array(out)[None, :]).all(axis=1)]
    mp = np.full(k, -1, dtype=np.int64)
    mp[nodes] = np.arange(len(nodes))
    X = mp[rows[:, nodes]]
    assert (X >= 0).all()
    return nodes, X.astype(np.uint8)


def orbit_lengths(X, d):
    par = list(range(d))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for row in X:
        for a in range(d):
            ra, rb = find(a), find(int(row[a]))
            if ra != rb:
                par[ra] = rb
    return tuple(sorted(Counter(find(a) for a in range(d)).values()))


def s_delta(E, lab, k, dm, inN):
    ok = np.ones(E.shape[0], dtype=bool)
    for o in range(k):
        if (dm >> o) & 1:
            continue
        pts = np.where(lab == o)[0]
        ok &= (lab[E[:, pts].astype(np.int64)] == o).all(axis=1)
    return int(ok.sum()), int((ok & inN).sum())


def generators_of(X, d, seed=1):
    """X (행 = 순열)의 군을 만드는 원소 몇 개를 무작위로 골라 낸다(0 기반 상 목록)."""
    order = X.shape[0]
    if order == 1:
        return []
    gens = []
    cur = cmpm.closure([], d)
    curkeys = cmpm.pack_keys(cur)
    rng = np.random.RandomState(seed)
    for i in rng.permutation(order):
        gk = cmpm.pack_keys(X[i][None, :])
        if gk[0] in curkeys:
            continue
        gens.append([int(v) for v in X[i]])
        cur = cmpm.closure(gens, d)
        curkeys = cmpm.pack_keys(cur)
        if cur.shape[0] == order:
            break
    assert cur.shape[0] == order, "생성원이 군 전체를 만들지 못했다"
    return gens


def parse_names(path):
    """GAP 출력의 X 줄: X m ci A kk d |X| [궤도] 이행 원시 가해 2군 "이름" 정칙없음"""
    out = {}
    for line in open(path, encoding="utf-8"):
        if not line.startswith("X "):
            continue
        mm = re.match(r'X (\d+) (\d+) (\d+) (\d+) (\d+) (\d+) \[([^\]]*)\] (\w+) (\w+) (\w+) (\w+) "([^"]*)" (\w+) (\w+)', line.strip())
        assert mm, line
        g = mm.groups()
        out[(int(g[0]), int(g[1]), int(g[2]), int(g[3]))] = dict(d=int(g[4]), order=int(g[5]), orbs=tuple(int(x) for x in g[6].split(",") if x.strip()),
                                                                 trans=g[7] == "true", prim=g[8], solv=g[9] == "true", is2=g[10] == "true", name=g[11],
                                                                 noreg=g[12] == "true", idg=g[13])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", nargs="+", required=True)
    ap.add_argument("--parts", required=True)
    ap.add_argument("--gap-out")
    ap.add_argument("--names")
    ap.add_argument("--cover-iso-out", help="N 쪽 최소 덮개가 둘 이상인 D >= 3 유형의 모든 최소 덮개의 X_Delta 생성원(GAP 입력)")
    ap.add_argument("--only-m", type=int)
    args = ap.parse_args()
    types = cmpm.read_dump(args.dump)
    if args.only_m is not None:
        types = [t for t in types if t["m"] == args.only_m]
    types.sort(key=lambda t: (t["m"], t["A"], t["ci"], t["kk"]))
    op = gzip.open if args.parts.endswith(".gz") else open
    recs = {}
    for line in op(args.parts, "rt", encoding="utf-8"):
        r = json.loads(line)
        recs[(r["m"], r["ci"], r["A"], r["kk"])] = r
    names = parse_names(args.names) if args.names else {}
    gapf = open(args.gap_out, "w", encoding="utf-8") if args.gap_out else None
    isof = open(args.cover_iso_out, "w", encoding="utf-8") if args.cover_iso_out else None
    if isof:
        isof.write("# analyze_lc_obstruction.py --cover-iso-out 가 낸 GAP 입력: D >= 3 이고 N 쪽 최소 덮개가 둘 이상인 유형마다 [m, ci, |A|, kk, 덮개 수, [[d, |X|, 생성원], ...]]. 점은 1..d.\nCOVERISO := [\n")
    if gapf:
        gapf.write("# analyze_lc_obstruction.py 가 낸 GAP 입력: D >= 3 인 유형마다 X_Delta(lc_N 크기의 첫 Delta 위)의 생성원. 점은 1..d.\nOBSTRUCT := [\n")
    rows = []
    nbad = 0
    for t in types:
        key = (t["m"], t["ci"], t["A"], t["kk"])
        r = recs[key]
        E, lab, reps, k, inN, Ntil = build_type(t)
        assert k == r["k"] and sorted(r["orbsz"]) == sorted(int((lab == i).sum()) for i in range(k)) and Ntil.shape[0] == r["nTil"]
        lcA, coversA = all_min_covers(k, r["minAll"])
        lcN, coversN = all_min_covers(k, r["minNorm"])
        assert lcA is not None
        first = coversN[0] if lcN else coversA[0]
        size = popcount(first)
        nodes, X = x_group(Ntil, k, first)
        sd, sdn = s_delta(E, lab, k, first, inN)
        orbs = orbit_lengths(X, len(nodes))
        # 점검: |S_Delta ∩ N| = |K| |X|
        if sdn != t["Ksz"] * X.shape[0]:
            print("# 어긋남: |S_Delta ∩ N| != |K||X|", key, sdn, t["Ksz"], X.shape[0])
            nbad += 1
        if lcN is not None and lcN < lcA:
            print("# 어긋남: lc_N < lc", key)
            nbad += 1
        # N 최소 덮개는 전체 덮개이기도 하다(M_N <= M_all)
        if lcN is not None and lcN == lcA and not set(coversN) <= set(coversA):
            print("# 어긋남: lc = lc_N 인데 N 쪽 최소 덮개가 전체 쪽 최소 덮개에 들지 않는다", key)
            nbad += 1
        insideA = sum(1 for p in r["minAll"] if (lcn.support_mask(p) & ~first) == 0)
        insideN = sum(1 for p in r["minNorm"] if (lcn.support_mask(p) & ~first) == 0)
        dsz = [r["orbsz"][o] for o in nodes]
        # N 쪽 최소 덮개 전부에서 (|X|, X 의 궤도 길이)가 같은가
        variants = set()
        isolist = []
        for dm in coversN:
            nodes_d, Xd = x_group(Ntil, k, dm)
            variants.add((Xd.shape[0], orbit_lengths(Xd, popcount(dm))))
            if isof and r["D"] >= 3 and len(coversN) > 1:
                gd = generators_of(Xd, len(nodes_d))
                isolist.append("[ %d, %d, [ %s ] ]" % (len(nodes_d), Xd.shape[0],
                                                       ", ".join("[ " + ", ".join(str(v + 1) for v in g) + " ]" for g in gd)))
        if isof and isolist:
            isof.write("  [ %d, %d, %d, %d, %d, [ %s ] ],\n" % (t["m"], t["ci"], t["A"], t["kk"], len(coversN), ", ".join(isolist)))
        print("O", t["m"], t["ci"], t["A"], t["kk"], t["Ksz"], k, sorted(r["orbsz"]), r["is2"], r["D"], r["c"], lcA, lcN if lcN else "-",
              len(coversA), len(coversN), size, dsz, sd, sdn, X.shape[0], list(orbs), insideA, insideN, flush=True)
        rows.append(dict(key=key, t=t, r=r, lc=lcA, lcN=lcN, nA=len(coversA), nN=len(coversN), size=size, sd=sd, sdn=sdn, nX=X.shape[0], orbs=orbs,
                         first=first, nodes=nodes, insideA=insideA, insideN=insideN, dsz=dsz, variants=variants,
                         sameCovers=(set(coversA) == set(coversN)) if lcN else None))
        if gapf and r["D"] >= 3:
            gens = generators_of(X, len(nodes))
            gapf.write("  [ %s, %d, %d, %d, %d, %d, %s ],\n" % (t["m"], t["ci"], t["A"], t["kk"], len(nodes), X.shape[0],
                                                                 "[ " + ", ".join("[ " + ", ".join(str(v + 1) for v in g) + " ]" for g in gens) + " ]"))
    if gapf:
        gapf.write("];\n")
        gapf.close()
    if isof:
        isof.write("];\n")
        isof.close()
    print("\n# ===== 요약")
    print("# 유형 수:", len(rows))
    d3 = [x for x in rows if x["r"]["D"] >= 3]
    d2 = [x for x in rows if x["r"]["D"] == 2]
    print("# D >= 3 인 유형:", len(d3), " 가운데 lc = lc_N 인 것:", sum(1 for x in d3 if x["lc"] == x["lcN"]), " lc_N 없음:", sum(1 for x in d3 if x["lcN"] is None))
    print("# D = 2 인 유형:", len(d2), " 가운데 lc_N 이 있는 것:", sum(1 for x in d2 if x["lcN"] is not None), "(0 이어야 한다)")
    if any(x["lcN"] is not None for x in d2) or any(x["lcN"] is None for x in d3):
        nbad += 1
    print("# D >= 3 인 유형 가운데 N 쪽 최소 덮개 전부에서 (|X|, 궤도 길이)가 하나뿐인 것:", sum(1 for x in d3 if len(x["variants"]) == 1), "/", len(d3),
          " 최소 덮개가 하나뿐인 것:", sum(1 for x in d3 if x["nN"] == 1),
          " 전체 쪽 최소 덮개의 집합이 N 쪽과 같은 것:", sum(1 for x in d3 if x["sameCovers"]))
    print("# D >= 3 인 유형의 (lc_N, |X|, X 의 Delta 위 궤도) 별 개수:")
    cnt = Counter((x["lcN"], x["nX"], x["orbs"]) for x in d3)
    for key in sorted(cnt):
        print("#   lc_N=%d |X|=%d 궤도=%s : %d" % (key[0], key[1], list(key[2]), cnt[key]))
    print("# D = 2 인 유형의 (lc, |Delta| 의 K-궤도 수, |S_Delta|/|K|, |S_Delta∩N|/|K|) 별 개수:")
    cnt2 = Counter((x["lc"], x["size"], x["sd"] // x["t"]["Ksz"], x["sdn"] // x["t"]["Ksz"]) for x in d2)
    for key in sorted(cnt2):
        print("#   lc=%d  |Delta|=%d  |S|/|K|=%d  |S∩N|/|K|=%d : %d" % (key + (cnt2[key],)))
    if names:
        miss = [x["key"] for x in d3 if x["key"] not in names]
        print("# GAP 이름이 없는 D >= 3 유형:", len(miss))
        for x in d3:
            nm = names.get(x["key"])
            if nm:
                if nm["order"] != x["nX"] or nm["d"] != len(x["nodes"]) or nm["orbs"] != x["orbs"]:
                    print("# 어긋남: GAP 이 센 위수·궤도가 파이썬과 다르다", x["key"], nm["order"], x["nX"], nm["orbs"], x["orbs"])
                    nbad += 1
                if not nm["noreg"]:
                    print("# 어긋남: GAP 이 X 에서 정칙 부분집합을 찾았다", x["key"])
                    nbad += 1
        def label(idg, order):
            return idg if idg != "ID_none" else "order_%d" % order
        # 같은 (lc_N, 군 번호, 궤도 길이)의 이름 표기는 하나만(첫 번째) 보인다; 표기는 실행마다 달라질 수 있다
        firstname = {}
        for x in d3:
            nm = names.get(x["key"])
            if nm:
                firstname.setdefault((x["lcN"], label(nm["idg"], nm["order"]), nm["orbs"]), nm["name"])
        for split, title in ((None, "전체"), (True, "P 가 2-군인 유형"), (False, "P 가 2-군이 아닌 유형")):
            tab = Counter((x["lcN"], label(names[x["key"]]["idg"], names[x["key"]]["order"]), names[x["key"]]["orbs"], names[x["key"]]["order"])
                          for x in d3 if x["key"] in names and (split is None or x["r"]["is2"] == split))
            print("# D >= 3 인 유형의 (lc_N, X 의 군 번호, Delta 위 궤도 길이, |X|) 별 개수 --", title, ":")
            for key in sorted(tab, key=lambda z: (z[0], z[3], z[1], z[2])):
                print("#   lc_N=%d  %s  (%s)  궤도=%s  |X|=%d : %d" % (key[0], key[1], firstname[(key[0], key[1], key[2])], list(key[2]), key[3], tab[key]))
        nm_primitive = Counter(nm["prim"] for nm in names.values())
        print("# X 의 원시성(\"true\"=Delta 위에서 이행적이고 원시, \"false\"=이행적이지만 원시 아님, \"intrans\"=이행적 아님):", dict(nm_primitive))
    print("# 점검 실패 수:", nbad)
    print("# 종료 코드", 1 if nbad else 0)
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())
