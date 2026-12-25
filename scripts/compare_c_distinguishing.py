#!/usr/bin/env python3
r"""
compare_c_distinguishing.py
===========================
안 나타나는 유형 (A, K) 마다 필요한 값의 수 c(A, K) (노트 3절 "일반 n (7)"의 명제 I)와
정규화군 몫 N~ = N_Gamma(K)/K 의 K-궤도 집합 O 위 구별수 D(N~, O) 를 같은 덤프에서 다시 계산해 견준다.

입력: scripts/dump_absent_types.g 의 출력("T ..." 줄). 각 줄에는 Gamma = V x| A 와 K 의 생성원(점 위 순열)이 있다.
이 스크립트는 GAP 없이 다음을 한다.
  1. Gamma 와 K 의 원소를 모두 만든다(numpy). K-궤도 O (k 개), N = N_Gamma(K) 를 구한다.
  2. Gamma 의 원소 gamma 마다 O 위의 분할 pi_gamma 를 만든다: 변 {orb(x), orb(gamma x)} 로 이은 연결성분.
     K-불변 함수 g_chi (chi: O -> 색) 가 gamma 에 고정되는 것은 chi 가 pi_gamma 의 블록마다 상수일 때와 같다.
     gamma 가 K 에 안 속하면 pi_gamma 는 이산 분할이 아니다(K 가 닫혔기 때문; 점검한다).
  3. c(A, K) = 모든 gamma 의 조건("chi 가 pi_gamma 의 어떤 블록에서 상수가 아니다")을 만족하는 chi: O -> {0..c-1} 이 있는 최소의 c.
     D(N~, O) = N 에 속한 gamma 의 조건만 쓴 같은 값. (gamma in N 이면 pi_gamma 는 N~ 의 원소가 O 에 하는 순열의 순환 분할이다.)
     따라서 D <= c 이고, P 가 2-군이면 등호(노트 명제 I). 이 둘을 SAT(CaDiCaL)로 구한다.
  4. 독립 점검: SAT 가 낸 chi 마다 점 위 함수 g 를 만들어 Gamma 의 원소 전체에서 g∘gamma = g 인 것을 센다(c 쪽은 |K| 여야 하고
     D 쪽은 N 안에서 센 값이 |K| 여야 한다). 작은 유형은 정의 그대로 모든 색칠을 훑어 c-1 색(또는 D-1 색)의 색칠이 없음도 확인한다.
  5. 이전 계산과 대조: notes/analyze_local_cover_output.txt 의 LC 줄(c)과 notes/analyze_all_absent_output.txt 의 ABSALL 줄(|N~|, 궤도, 정칙 부분집합)과
     (m, |A|, |K|, k, K-궤도 크기)별 다중집합이 같은지 본다.

사용:  python3 -I scripts/compare_c_distinguishing.py --dump 덤프1.txt [덤프2.txt ...] [--lc notes/analyze_local_cover_output.txt]
                                                      [--absall notes/analyze_all_absent_output.txt] [--brute-limit 20000]
                                                      [--only-m M] [--save 분할자료.jsonl.gz] [--show-gaps]
       (덤프는 .gz 도 읽는다. 704개 전체: --dump notes/dump_absent_types_output.txt.gz)
출력: 유형마다 R 줄, 끝에 요약. 어긋나는 점검이 있으면 종료 코드 1.
  R m ci |A| kk |K| k [K-궤도 크기] |Gamma| |N| |N~| [N~ 의 O 위 궤도] 2군 D c nAll nNorm nExtra
      2군 = Gamma 가 2-군인가(P 가 2-군), nAll = 비자명 분할의 최소(가장 고운) 개수(전체 gamma), nNorm = 같은 것(gamma in N),
      nExtra = N 밖의 gamma 가 내는 분할 가운데 N 안의 어떤 분할보다도 곱지 않은(= 새 조건을 주는) 것의 수.
2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import ast
import gzip
import re
import sys
from collections import Counter, defaultdict
from itertools import product

import numpy as np
from pysat.solvers import Cadical153

# ---------------------------------------------------------------- 파싱


def parse_bracket_tokens(s):
    """공백으로 나뉜, 정수 또는 대괄호가 균형 잡힌 묶음의 목록 (GAP 출력용)."""
    toks, i, n = [], 0, len(s)
    while i < n:
        if s[i].isspace():
            i += 1
            continue
        if s[i] == "[":
            depth, j = 0, i
            while j < n:
                if s[j] == "[":
                    depth += 1
                elif s[j] == "]":
                    depth -= 1
                    if depth == 0:
                        break
                j += 1
            toks.append(ast.literal_eval(s[i:j + 1]))
            i = j + 1
        else:
            j = i
            while j < n and not s[j].isspace():
                j += 1
            toks.append(s[i:j])
            i = j
    return toks


def read_dump(paths):
    types = []
    for p in paths:
        opener = gzip.open if p.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8") as f:
            txt = f.read().replace("\\\n", "")
        for line in txt.split("\n"):
            if not line.startswith("T "):
                continue
            t = parse_bracket_tokens(line[2:])
            # m ci |A| kk |K| k [sizes] |N| [sizesA] [gamma gens] [K gens]
            m, ci, a, kk, ksz, k = (int(x) for x in t[:6])
            sizes, nN, sizesA, ggens, kgens = t[6], int(t[7]), t[8], t[9], t[10]
            types.append(dict(m=m, ci=ci, A=a, kk=kk, Ksz=ksz, k=k, sizes=tuple(sorted(sizes)), Ngap=nN,
                              sizesA=tuple(sizesA), ggens=ggens, kgens=kgens, src=p))
    return types

# ---------------------------------------------------------------- 군 연산 (numpy)


def pack_keys(arr):
    n = arr.shape[1]
    if n > 16:                                      # 점이 17개 이상(m = 5: 32개)이면 행 전체를 바이트 열쇠(void)로 쓴다
        assert n <= 255
        return np.ascontiguousarray(arr.astype(np.uint8)).view(np.dtype((np.void, n))).ravel()
    keys = np.zeros(arr.shape[0], dtype=np.uint64)
    for i in range(n):
        keys |= arr[:, i].astype(np.uint64) << np.uint64(4 * i)
    return keys


def closure(gens, n):
    """점 0..n-1 위 순열 생성원들(0 기반 상 목록)이 만드는 군의 원소 전부 (행 하나 = 순열 하나)."""
    gl = []
    for g in gens:
        g = np.array(g, dtype=np.uint8)
        if not np.array_equal(g, np.arange(n, dtype=np.uint8)):
            gl.append(g)
    ident = np.arange(n, dtype=np.uint8)[None, :]
    rows = [ident]
    seen = pack_keys(ident)
    frontier = ident
    while frontier.shape[0] > 0 and gl:
        cands = np.concatenate([g[frontier] for g in gl], axis=0)
        ck = pack_keys(cands)
        uk, ui = np.unique(ck, return_index=True)
        mask = ~np.isin(uk, seen)
        uk, ui = uk[mask], ui[mask]
        if len(uk) == 0:
            break
        new = cands[ui]
        rows.append(new)
        seen = np.union1d(seen, uk)
        frontier = new
    return np.concatenate(rows, axis=0)


def is_two_group(order):
    return order & (order - 1) == 0

# ---------------------------------------------------------------- 분할과 SAT


def components(adj, k):
    """k x k 대칭 불리언 행렬의 연결성분을 (정렬된 블록들의) 튜플로."""
    seen = [False] * k
    blocks = []
    for s in range(k):
        if seen[s]:
            continue
        stack, comp = [s], []
        seen[s] = True
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in range(k):
                if adj[u][v] and not seen[v]:
                    seen[v] = True
                    stack.append(v)
        blocks.append(tuple(sorted(comp)))
    return tuple(sorted(blocks))


def pair_index(k):
    idx, c = {}, 0
    for i in range(k):
        for j in range(i + 1, k):
            idx[(i, j)] = c
            c += 1
    return idx


def pairs_mask(blocks, pidx):
    mk = 0
    for b in blocks:
        for x in range(len(b)):
            for y in range(x + 1, len(b)):
                mk |= 1 << pidx[(b[x], b[y])]
    return mk


def minimal_partitions(parts, pidx):
    """parts: 분할(블록 튜플)의 목록. 다른 분할보다 곱지 않은 것(= 더 약한 조건)을 지운 가장 고운 분할들."""
    items = sorted({pairs_mask(p, pidx): p for p in parts}.items(), key=lambda t: bin(t[0]).count("1"))
    kept = []
    for mk, p in items:
        if any((q & ~mk) == 0 for q, _ in kept):   # kept 의 q 가 mk 보다 곱거나 같다 => mk 의 조건은 q 의 조건에서 따라 나온다
            continue
        kept.append((mk, p))
    return kept


def sat_min_colors(k, parts, rmax):
    """chi: O -> {0..r-1} 이 모든 분할의 어떤 블록에서 상수가 아닌 최소 r 과 그 chi. 없으면 (None, None)."""
    for r in range(1, rmax + 1):
        sol = sat_colors(k, parts, r)
        if sol is not None:
            return r, sol
    return None, None


def sat_colors(k, parts, r):
    nv = 0

    def new():
        nonlocal nv
        nv += 1
        return nv
    x = [[new() for _ in range(r)] for _ in range(k)]
    clauses = []
    for o in range(k):
        clauses.append([x[o][c] for c in range(r)])
        for c1 in range(r):
            for c2 in range(c1 + 1, r):
                clauses.append([-x[o][c1], -x[o][c2]])
    clauses.append([x[0][0]])                       # 색의 이름을 바꿔도 되므로 궤도 0 의 색을 0 으로 고정
    d = {}

    def dv(a, b):
        if (a, b) not in d:
            v = new()
            d[(a, b)] = v
            for c in range(r):
                clauses.append([-v, -x[a][c], -x[b][c]])
        return d[(a, b)]
    for p in parts:
        lits = []
        for b in p:
            for t in range(len(b) - 1):
                lits.append(dv(b[t], b[t + 1]))
        if not lits:
            return None                             # 이산 분할: 조건을 만족할 수 없다
        clauses.append(lits)
    with Cadical153(bootstrap_with=clauses) as s:
        if not s.solve():
            return None
        model = set(l for l in s.get_model() if l > 0)
    chi = []
    for o in range(k):
        cs = [c for c in range(r) if x[o][c] in model]
        assert len(cs) == 1
        chi.append(cs[0])
    return chi

# ---------------------------------------------------------------- 한 유형의 계산


def analyze_type(t, brute_limit, rmax=8):
    m = t["m"]
    n = 2 ** m
    E = closure([[v - 1 for v in g] for g in t["ggens"]], n)
    Kel = closure([[v - 1 for v in g] for g in t["kgens"]], n)
    NG = E.shape[0]
    assert NG == n * t["A"], ("Gamma 의 위수", NG, n * t["A"])
    assert Kel.shape[0] == t["Ksz"], ("K 의 위수", Kel.shape[0], t["Ksz"])
    # K-궤도
    rep = Kel.min(axis=0)                           # 점 x 의 궤도 대표 = 궤도의 최소 점
    reps = sorted(set(int(v) for v in rep))
    lab_of_rep = {r: i for i, r in enumerate(reps)}
    lab = np.array([lab_of_rep[int(rep[x])] for x in range(n)], dtype=np.int64)
    k = len(reps)
    sizes = tuple(sorted(int((lab == i).sum()) for i in range(k)))
    assert k == t["k"] and sizes == t["sizes"], ("K-궤도", k, sizes, t["k"], t["sizes"])
    # 정규화군
    Kkeys = pack_keys(Kel)
    Einv = np.argsort(E, axis=1).astype(np.uint8)
    inN = np.ones(NG, dtype=bool)
    for kg in t["kgens"]:
        kg = np.array(kg, dtype=np.uint8) - 1
        kk = kg[Einv]                                # x -> kg[gamma^-1 x]
        conj = np.take_along_axis(E, kk.astype(np.int64), axis=1)   # x -> gamma[kg[gamma^-1 x]]
        inN &= np.isin(pack_keys(conj), Kkeys)
    nN = int(inN.sum())
    assert nN == t["Ngap"], ("N 의 위수(GAP 과 다름)", nN, t["Ngap"])
    inK = np.isin(pack_keys(E), Kkeys)
    assert int(inK.sum()) == t["Ksz"]
    # N~ 의 O 위 작용: gamma 의 O 위 순열 = (lab[gamma[rep_o]])_o
    Ntil = np.unique(lab[E[inN][:, reps]], axis=0)
    nTil = Ntil.shape[0]
    assert nTil * t["Ksz"] == nN, "N~ 가 O 위에 충실하지 않음"
    # N~ 의 궤도
    par = list(range(k))

    def find(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for row in Ntil:
        for a in range(k):
            ra, rb = find(a), find(int(row[a]))
            if ra != rb:
                par[ra] = rb
    tilorbs = tuple(sorted(Counter(find(a) for a in range(k)).values()))
    # 분할: gamma 마다 인접 행렬 (변 {lab[x], lab[gamma x]})
    sel = ~inK
    Es = E[sel]
    Ns = inN[sel]
    cnt = Es.shape[0]
    blab = lab[Es.astype(np.int64)]                  # (cnt, n): lab[gamma x]
    alab = lab[None, :]
    idx = (np.arange(cnt, dtype=np.int64)[:, None] * (k * k) + alab * k + blab).ravel()
    adj = np.zeros(cnt * k * k, dtype=bool)
    adj[idx] = True
    adj = adj.reshape(cnt, k, k)
    adj |= adj.transpose(0, 2, 1)
    packed = np.packbits(adj.reshape(cnt, k * k), axis=1)
    uniq, inv = np.unique(packed, axis=0, return_inverse=True)
    inv = inv.ravel()
    allp = np.zeros(len(uniq), dtype=bool)
    normp = np.zeros(len(uniq), dtype=bool)
    allp[inv] = True
    normp[inv[Ns]] = True
    unb = np.unpackbits(uniq, axis=1)[:, :k * k].reshape(-1, k, k)
    pidx = pair_index(k)
    allparts, normparts = [], []
    for u in range(len(uniq)):
        blocks = components(unb[u].astype(bool), k)
        if all(len(b) == 1 for b in blocks):
            raise AssertionError("K 밖의 원소가 이산 분할을 낸다(K 가 닫히지 않았다)")
        pr = tuple(b for b in blocks if len(b) >= 2)
        if allp[u]:
            allparts.append(pr)
        if normp[u]:
            normparts.append(pr)
    minAll = minimal_partitions(allparts, pidx)
    minNorm = minimal_partitions(normparts, pidx)
    # N 밖의 gamma 가 내는 새 조건: minAll 에서 N 안의 분할의 어떤 것보다도 곱지 않은(= 못 따라 나오는) 것
    normmasks = [mk for mk, _ in minNorm]
    extra = [p for mk, p in minAll if not any((q & ~mk) == 0 for q in normmasks)]
    D, chiD = sat_min_colors(k, [p for _, p in minNorm], rmax)
    c, chiC = sat_min_colors(k, [p for _, p in minAll], rmax)
    # 독립 점검 1: SAT 가 낸 색칠을 정의 그대로 확인
    for name, r, chi, onlyN in (("c", c, chiC, False), ("D", D, chiD, True)):
        g = np.array([chi[lab[x]] for x in range(n)], dtype=np.int64)
        eq = (g[E.astype(np.int64)] == g[None, :]).all(axis=1)
        got = int((eq & inN).sum()) if onlyN else int(eq.sum())
        assert got == t["Ksz"], ("SAT 색칠이 정의 그대로의 점검에 어긋남", name, got, t["Ksz"])
    # 독립 점검 2: 작은 유형은 모든 색칠을 훑어 (c-1) 색, (D-1) 색의 색칠이 없음을 확인
    brute = ""
    rr = c - 1
    if rr >= 2 and rr ** (k - 1) <= brute_limit and rr ** (k - 1) * NG <= 50000000:
        if brute_exists(E, inN, lab, k, n, rr, False, t["Ksz"]):
            raise AssertionError(("정의 그대로 훑었더니 더 적은 색의 색칠이 있다", "c", rr))
        brute += "c"
    rr = D - 1
    nonid = Ntil[~(Ntil == np.arange(k)[None, :]).all(axis=1)]
    if rr >= 2 and rr ** (k - 1) * max(1, nonid.shape[0]) * k <= BRUTE_TIL_BUDGET:
        if brute_exists_til(nonid, k, rr):
            raise AssertionError(("N~ 쪽에서 정의 그대로 훑었더니 더 적은 색의 구별 색칠이 있다", "D", rr))
        brute += "D"
    orbsz = [int((lab == i).sum()) for i in range(k)]
    return dict(k=k, sizes=sizes, NG=NG, nN=nN, nTil=nTil, tilorbs=tilorbs, is2=is_two_group(NG), D=D, c=c,
                nAll=len(minAll), nNorm=len(minNorm), nExtra=len(extra), brute=brute or "-",
                orbsz=orbsz, minAll=[p for _, p in minAll], minNorm=[p for _, p in minNorm], extra=extra,
                tilgens=[list(map(int, row)) for row in Ntil[:0]])


BRUTE_TIL_BUDGET = 1500000000


def brute_exists_til(nonid, k, r):
    """N~ 의 항등이 아닌 원소(O 위 순열; 행마다 sigma[o] = 상)가 모두 색칠을 움직이는(chi∘sigma != chi) r 색 이하의 색칠이 있나.
    색의 이름을 바꿔도 되므로 궤도 0 의 색을 0 으로 두고 r^(k-1) 개를 모두 훑는다."""
    total = r ** (k - 1)
    pw = np.array([r ** i for i in range(k - 1)], dtype=np.int64)
    chunk = 200000
    for start in range(0, total, chunk):
        idxs = np.arange(start, min(total, start + chunk), dtype=np.int64)
        digs = (idxs[:, None] // pw[None, :]) % r
        chis = np.concatenate([np.zeros((len(idxs), 1), dtype=np.int64), digs], axis=1)
        ok = np.ones(len(idxs), dtype=bool)
        for sig in nonid:
            ok &= ~(chis[:, sig] == chis).all(axis=1)
            if not ok.any():
                break
        if ok.any():
            return True
    return False


def brute_exists(E, inN, lab, k, n, r, onlyN, ksz):
    """r 색 이하의 K-불변 함수 가운데 Gamma(onlyN 이면 N) 안정화군이 K 인 것이 있나 (정의 그대로, 모든 색칠)."""
    Ei = E.astype(np.int64)
    Ei = Ei[inN] if onlyN else Ei
    # 색칠 chi: 0..r^k-1 (궤도 0 의 색 0 으로 고정해 r 배를 줄인다)
    total = r ** (k - 1)
    chunk = max(1, 4000000 // max(1, Ei.shape[0] * n // 64 + 1))
    chunk = min(chunk, total)
    pw = np.array([r ** i for i in range(k - 1)], dtype=np.int64)
    for start in range(0, total, chunk):
        idxs = np.arange(start, min(total, start + chunk), dtype=np.int64)
        digs = (idxs[:, None] // pw[None, :]) % r        # (M, k-1)
        chis = np.concatenate([np.zeros((len(idxs), 1), dtype=np.int64), digs], axis=1)  # (M, k)
        g = chis[:, lab]                                  # (M, n)
        for j in range(len(idxs)):
            gj = g[j]
            if int((gj[Ei] == gj[None, :]).all(axis=1).sum()) == ksz:
                return True
    return False

# ---------------------------------------------------------------- 이전 출력과 대조


def parse_lc(path):
    out = []
    for line in open(path, encoding="utf-8"):
        if line.startswith("LC "):
            tk = line.split()
            m, ci, a, kk, ksz, k = (int(x) for x in tk[1:7])
            sizes = tuple(sorted(ast.literal_eval(tk[7])))
            lc, c = int(tk[8]), int(tk[9])
            out.append(((m, a, ksz, k, sizes), lc, c))
    return out


def parse_absall(path):
    out = []
    for line in open(path, encoding="utf-8"):
        if line.startswith("ABSALL "):
            tk = parse_bracket_tokens(line[len("ABSALL "):])
            m, ci, a, ksz, k = (int(x) for x in tk[:5])
            sizes = tuple(sorted(tk[5]))
            nTil = int(tk[6])
            orbs = tuple(sorted(tk[7]))
            d8, is2, reg = tk[8] == "true", tk[9] == "true", tk[10] == "true"
            out.append(((m, a, ksz, k, sizes), nTil, orbs, d8, is2, reg))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", nargs="+", required=True)
    ap.add_argument("--lc")
    ap.add_argument("--absall")
    ap.add_argument("--brute-limit", type=int, default=20000, help="정의 그대로 훑을 색칠 수의 상한(r^(k-1))")
    ap.add_argument("--only-m", type=int)
    ap.add_argument("--save", help="유형마다 K-궤도 크기, 가장 고운 분할(전체와 N 쪽)을 JSON 줄로 저장(.gz 가능)")
    ap.add_argument("--show-gaps", action="store_true", help="c > D 인 유형마다 N 쪽 분할과 새 조건(extra)을 G 줄로 보인다")
    args = ap.parse_args()
    types = read_dump(args.dump)
    if args.only_m is not None:
        types = [t for t in types if t["m"] == args.only_m]
    types.sort(key=lambda t: (t["m"], t["A"], t["ci"], t["kk"]))
    results = []
    saver = None
    if args.save:
        import gzip as _gz
        saver = (_gz.open if args.save.endswith(".gz") else open)(args.save, "wt", encoding="utf-8")
    import json as _json
    for t in types:
        res = analyze_type(t, args.brute_limit)
        res["t"] = t
        results.append(res)
        print("R", t["m"], t["ci"], t["A"], t["kk"], t["Ksz"], res["k"], list(res["sizes"]), res["NG"], res["nN"], res["nTil"],
              list(res["tilorbs"]), res["is2"], res["D"], res["c"], res["nAll"], res["nNorm"], res["nExtra"], res["brute"], flush=True)
        if args.show_gaps and res["c"] > res["D"]:
            fmt = lambda parts: " ".join("{" + ",".join(str(o) for o in b) + "}" for p in parts for b in [None] and [] ) if False else \
                " | ".join("".join("{" + ",".join(str(o) for o in b) + "}" for b in p) for p in parts)
            print("G", t["m"], t["ci"], t["A"], t["kk"], "궤도 크기", res["orbsz"], "D", res["D"], "c", res["c"],
                  "N 쪽:", fmt(res["minNorm"]), "; 새 조건:", fmt(res["extra"]))
        if saver:
            saver.write(_json.dumps(dict(m=t["m"], ci=t["ci"], A=t["A"], kk=t["kk"], Ksz=t["Ksz"], k=res["k"], orbsz=res["orbsz"],
                                         NG=res["NG"], nN=res["nN"], nTil=res["nTil"], tilorbs=list(res["tilorbs"]), is2=res["is2"],
                                         D=res["D"], c=res["c"], minAll=res["minAll"], minNorm=res["minNorm"])) + "\n")
    if saver:
        saver.close()
    bad = 0
    # ---- 요약
    print("\n# ===== 요약")
    byM = defaultdict(int)
    for r in results:
        byM[r["t"]["m"]] += 1
    print("# 유형 수:", dict(sorted(byM.items())), "합계", len(results))
    pair = Counter((r["is2"], r["D"], r["c"]) for r in results)
    print("# (2-군 P 인가, D, c) 별 개수:")
    for key in sorted(pair):
        print("#   ", key, pair[key])
    gap = [r for r in results if r["c"] > r["D"]]
    print("# c > D 인 유형 수:", len(gap), "  c = D 인 유형 수:", len(results) - len(gap))
    two = [r for r in results if r["is2"]]
    print("# 2-군 P 인 유형 중 c != D :", sum(1 for r in two if r["c"] != r["D"]), "(0 이어야 한다), 개수", len(two))
    if any(r["c"] < r["D"] for r in results):
        print("# 어긋남: c < D 인 유형이 있다")
        bad += 1
    print("# D = 2 (N~ 에 정칙 부분집합이 있다) 인 유형 수:", sum(1 for r in results if r["D"] == 2))
    print("# c = 2 인 유형 수(0 이어야 한다):", sum(1 for r in results if r["c"] == 2))
    if any(r["c"] == 2 for r in results):
        bad += 1
    # ---- 이전 출력과 대조 (덤프에 들어 있는 m 만)
    msPresent = set(r["t"]["m"] for r in results)
    if args.lc:
        lc = parse_lc(args.lc)
        old = Counter((key, c) for key, _, c in lc)
        new = Counter(((r["t"]["m"], r["t"]["A"], r["t"]["Ksz"], r["k"], r["sizes"]), r["c"]) for r in results)
        old = Counter({k_: v for k_, v in old.items() if k_[0][0] in msPresent})
        same = old == new
        print("# 이전 LC 줄의 (m, |A|, |K|, k, 궤도 크기, c) 다중집합과 같은가:", same, " (이전", sum(old.values()), "개, 이번", sum(new.values()), "개)")
        if not same:
            bad += 1
            for key in sorted(set(old) | set(new)):
                if old[key] != new[key]:
                    print("#   다름", key, "이전", old[key], "이번", new[key])
    if args.absall:
        ab = parse_absall(args.absall)
        old = Counter((key, nTil, orbs, is2, reg) for key, nTil, orbs, d8, is2, reg in ab)
        new = Counter(((r["t"]["m"], r["t"]["A"], r["t"]["Ksz"], r["k"], r["sizes"]), r["nTil"], r["tilorbs"], r["is2"], r["D"] == 2)
                      for r in results)
        old = Counter({k_: v for k_, v in old.items() if k_[0][0] in msPresent})
        same = old == new
        print("# 이전 ABSALL 줄의 (m, |A|, |K|, k, 궤도, |N~|, N~ 궤도, 2-군, 정칙 부분집합 유무) 다중집합과 같은가:", same,
              " (이전", sum(old.values()), "개, 이번", sum(new.values()), "개)")
        if not same:
            bad += 1
            for key in sorted(set(old) | set(new), key=str):
                if old[key] != new[key]:
                    print("#   다름", key, "이전", old[key], "이번", new[key])
    print("# 종료 코드", 1 if bad else 0)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
