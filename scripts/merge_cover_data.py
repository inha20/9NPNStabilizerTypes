#!/usr/bin/env python3
r"""
merge_cover_data.py
===================
`scripts/export_cover_data.g` 의 MergeData(K 의 오른쪽 잉여류마다 K-궤도 위 연결성분 분할을 만들고 가장 고운 것만 남긴다)를 numpy 로 다시 한다.
GAP 으로는 m = 4, A = GL(4,2) 와 그 위수 1344 인 부분군 둘(류 134, 135, 137)의 닫힌 K(잉여류 최대 322,560 개)가 K 하나에 수십 분에서 몇 시간 걸려서
(코셋 15만 개까지 8분이 걸리고 갈수록 느려졌다), 군의 원소 전부를 한 번에 훑는 이 코드로 낸다. GAP 쪽 코드와 같은 줄 형식을 낸다.

입력은 `scripts/export_cover_dump.g` 의 출력이다: Gamma = V x| A 의 생성원(# GAMMAGENS 줄)과 K 마다 한 줄(D 줄: 위수, 궤도 수, 궤도 크기, 닫힘,
점 -> K-궤도 번호, K 의 생성원). 이 코드는 Gamma 와 K 의 원소를 생성원에서 직접 닫아(BFS) 위수가 GAP 이 낸 것과 같은지, K-궤도가 GAP 이 낸 것과 같은지 점검하고
(어긋나면 멈춘다), Gamma 의 모든 원소 g 마다 "K-궤도 orb(x) 와 orb(x^g) 를 이은" 연결성분 분할을 만든다.
K 의 원소 k 에 대해 P_(kg) = P_(gk) = P_g 이므로(분할은 K 의 두쪽 잉여류만 보면 된다) 오른쪽 잉여류 대표원 대신 원소 전부를 써도 같은 분할 집합이 나온다.
이산수(모든 K-궤도를 제자리에 두는 K 밖의 잉여류의 수)는 (모든 K-궤도를 제자리에 두는 원소의 수 - |K|) / |K| 이다. 가장 고운 분할만 남기는 규칙과 줄의 순서는
MergeData 와 같다(분할 큐의 정렬 열쇠: 대표가 자기 자신이 아닌 점의 수, 그 다음 대표 목록의 사전식 순서).

출력 줄(한 줄 = 한 K):  C ci kk |K| k [K 의 점 위 궤도 크기] 닫힘 이산수 분할수 [분할 1] [분할 2] ...

사용:  python3 -I scripts/merge_cover_data.py 덤프파일 [덤프파일 ...] [--out 출력파일] [--skip-above N] [--quiet] [--compare-export 내보내기파일]
  덤프에 X 줄(같은 GAP 세션에서 MergeData 로 낸 줄; export_cover_dump.g 의 DUMP_CHECK_BELOW)이 있는 K 는 이쪽 결과와 줄 전체(이산수, 분할 목록과 순서)가 같은지 견주고,
  하나라도 다르면 멈춘다. 다른 GAP 세션의 내보내기와는 견줄 수 없다(같은 류의 대표원이 세션마다 켤레만큼 다를 수 있어 분할이 점의 번호만큼 달라진다).
  --skip-above N 을 주면 닫히지 않았고 |Gamma|/|K| > N 인 K 는 export_cover_data.g 처럼 분할 없이 'skip' 으로 쓴다(그 줄들은 안 나타남 판정에 쓰이지 않는다).
  --compare-export 파일 을 주면 합친 블록마다 그 내보내기 파일(.gz 가능)에서 머리줄('# EXPORT ci=.. |A|=.. sizes=..')이 같은 블록을 찾아 K 줄 전체가 줄 하나하나 같은지 견주고,
  하나라도 다르면 멈춘다(머리줄이 같은 블록이 없는 덤프는 견주지 않고 그 수를 적는다). 저장된 notes/cover_export_m4.txt.gz 의 류 134, 135, 137 블록이 덤프에서 나온 것임을 확인하는 데 쓴다.

2026-12-25. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import gzip
import re
import sys
import time
from collections import Counter, defaultdict

import numpy as np


def read_text(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        return f.read().replace("\r", "").replace("\\\n", "").replace("\n", "\n")


def intlist(s):
    return [int(x) for x in re.findall(r"\d+", s)]


def parse_dump(path):
    """덤프 파일 하나 -> dict(m, ci, order, sizes, n2, gorder, nK, ggens, Ks)."""
    txt = read_text(path)
    # GAP 이 긴 줄을 어디서 자르든 한 줄로 이어 붙인다(자른 곳은 공백이 아니라 줄바꿈뿐이다)
    txt = re.sub(r"\n(?!(# |D |C |X ))", "", txt)
    out = []
    cur = None
    for line in txt.split("\n"):
        if line.startswith("X "):
            cur["X"][intlist(line)[1]] = intlist(line)      # kk -> [ci, kk, |K|, k, 크기..., 닫힘, 이산수, 분할수, 분할들...]
        elif line.startswith("# DUMP"):
            mt = re.match(r"# DUMP m=(\d+) ci=(\d+) \|A\|=(\d+) sizes=\[([\d, ]*)\] n2=(\d+) \|Gamma\|=(\d+) nK=(\d+)", line)
            cur = dict(m=int(mt.group(1)), ci=int(mt.group(2)), order=int(mt.group(3)), sizes=tuple(intlist(mt.group(4))),
                       n2=int(mt.group(5)), gorder=int(mt.group(6)), nK=int(mt.group(7)), ggens=None, Ks=[], X={}, path=path)
            out.append(cur)
        elif line.startswith("# GAMMAGENS"):
            body = line[len("# GAMMAGENS"):]
            cur["ggens"] = [intlist(g) for g in re.findall(r"\[([\d, ]+)\]", body[body.index("[") + 1:body.rindex("]")])]
        elif line.startswith("D "):
            mt = re.match(r"D (\d+) (\d+) (\d+) (\d+) \[([\d, ]*)\] (\d) orb=\[([\d, ]*)\] gens=\[(.*)\]\s*$", line)
            if not mt:
                sys.exit("D 줄을 읽지 못함: " + line[:120])
            gens = [intlist(g) for g in re.findall(r"\[([\d, ]+)\]", mt.group(8))]
            cur["Ks"].append(dict(ci=int(mt.group(1)), kk=int(mt.group(2)), ordK=int(mt.group(3)), k=int(mt.group(4)),
                                  sizes=tuple(intlist(mt.group(5))), closed=int(mt.group(6)), orb=intlist(mt.group(7)), gens=gens))
    return out


def export_blocks(path):
    """내보내기 파일 -> {머리줄: [K 줄들]}. 머리줄은 '# EXPORT ci=.. |A|=.. sizes=[..]' 그대로이고 K 줄은 'C ' 로 시작한다(skip 줄 포함)."""
    txt = re.sub(r"\n(?!(# |C ))", "", read_text(path))
    out = {}
    cur = None
    for line in txt.split("\n"):
        if line.startswith("# EXPORT"):
            if line in out:
                sys.exit("내보내기 파일에 같은 머리줄이 둘: " + line[:80])
            cur = out.setdefault(line, [])
        elif line.startswith("C ") and cur is not None:
            cur.append(line)
    return out


def pack(arr, bits=4):
    """(N, w) 정수 배열(값 < 2^bits, w*bits <= 64)을 uint64 열쇠로 묶는다."""
    key = np.zeros(arr.shape[0], dtype=np.uint64)
    for i in range(arr.shape[1]):
        key |= arr[:, i].astype(np.uint64) << np.uint64(bits * i)
    return key


def unpack(keys, w, bits=4):
    mask = np.uint64((1 << bits) - 1)
    return np.stack([((keys >> np.uint64(bits * i)) & mask).astype(np.int16) for i in range(w)], axis=1)


def closure(gens, n2):
    """생성원(0-기준 상 목록)이 낳는 군의 원소 전부를 (N, n2) int16 배열로 낸다(BFS)."""
    ident = np.arange(n2, dtype=np.int16)[None, :]
    allk = pack(ident)
    frontier = ident
    elems = [ident]
    gens = [np.array(g, dtype=np.int16) for g in gens]
    while frontier.shape[0]:
        newk_list, new_list = [], []
        for g in gens:
            cand = g[frontier]                      # x -> g(frontier(x)) : 먼저 frontier, 다음 g
            newk_list.append(pack(cand))
            new_list.append(cand)
        keys = np.concatenate(newk_list)
        cands = np.concatenate(new_list)
        uk, idx = np.unique(keys, return_index=True)
        fresh = ~np.isin(uk, allk, assume_unique=False)
        uk, idx = uk[fresh], idx[fresh]
        if uk.size == 0:
            break
        frontier = cands[idx]
        elems.append(frontier)
        allk = np.sort(np.concatenate([allk, uk]))
    return np.concatenate(elems)


def components(G, orb, k):
    """G: (N, n2) 원소(점 -> 점, 0-기준), orb: 길이 n2 의 점 -> K-궤도 번호(0-기준). 반환: (N, k) 가장 작은 번호를 대표로 하는 연결성분 분할."""
    N, n2 = G.shape
    orb = np.array(orb, dtype=np.int16)
    L = orb[G]                                      # (N, n2): 점 x 의 상의 K-궤도 번호
    lab = np.tile(np.arange(k, dtype=np.int16), (N, 1))
    rows = np.arange(N)
    while True:
        before = lab.copy()
        for x in range(n2):
            a = int(orb[x])
            b = L[:, x]
            la = lab[:, a].copy()
            lb = lab[rows, b]
            mn = np.minimum(la, lb)
            lab[:, a] = mn
            lab[rows, b] = mn
        if np.array_equal(before, lab):
            break
    return lab


def minimal_partitions(parts, k):
    """parts: (n, k) 서로 다른 분할(0-기준 대표 목록, 이산 제외). 가장 고운 것만 MergeData 의 순서로 낸다."""
    n = parts.shape[0]
    nonroot = (parts != np.arange(k, dtype=np.int16)[None, :]).sum(axis=1)
    keys = [parts[:, i] for i in range(k - 1, -1, -1)] + [nonroot]
    order = np.lexsort(keys)                        # 먼저 nonroot, 같으면 대표 목록의 사전식
    parts = parts[order]
    # 쌍 마스크: 같은 블록에 든 쌍 (i<j) 의 집합(최대 120 비트 = uint64 둘)
    npair = k * (k - 1) // 2
    nw = (npair + 63) // 64
    mask = np.zeros((n, nw), dtype=np.uint64)
    t = 0
    for i in range(k):
        for j in range(i + 1, k):
            same = (parts[:, i] == parts[:, j]).astype(np.uint64)
            mask[:, t // 64] |= same << np.uint64(t % 64)
            t += 1
    minimal_idx = []
    M = np.zeros((0, nw), dtype=np.uint64)
    for q in range(n):
        qm = mask[q]
        if M.shape[0]:
            sub = ((M & qm[None, :]) == M).all(axis=1)       # M 의 분할이 q 보다 고운가(쌍 집합이 q 의 부분집합)
            if sub.any():
                continue
        minimal_idx.append(q)
        M = np.vstack([M, qm[None, :]]) if M.shape[0] < 64 else np.concatenate([M, qm[None, :]])
    return parts[minimal_idx]


def fmt_list(v):
    return "[ " + ", ".join(str(int(x)) for x in v) + " ]"


def process(dump, skip_above=None, progress=True):
    """덤프 하나(A 하나)를 처리해 줄들의 목록과 {kk: 줄 정보}를 낸다. 같은 세션의 GAP 줄(X 줄)이 있으면 줄 전체를 견준다.
    progress 가 거짓이면 K 마다 적는 진행 줄을 적지 않는다(요약 줄은 늘 적는다)."""
    n2 = dump["n2"]
    nchk = nbad = 0
    t0 = time.time()
    G = closure([[x - 1 for x in g] for g in dump["ggens"]], n2)
    if G.shape[0] != dump["gorder"]:
        sys.exit("Gamma 의 위수가 GAP 과 다름: %d != %d" % (G.shape[0], dump["gorder"]))
    if progress:
        print("# ci=%d |A|=%d Gamma 의 원소 %d개를 생성원에서 닫음 (%.1f초)" % (dump["ci"], dump["order"], G.shape[0], time.time() - t0), file=sys.stderr)
    lines = []
    info = {}
    for Kd in dump["Ks"]:
        t1 = time.time()
        k = Kd["k"]
        if skip_above is not None and not Kd["closed"] and dump["gorder"] // Kd["ordK"] > skip_above:
            lines.append("C %d %d %d %d %s %d skip" % (Kd["ci"], Kd["kk"], Kd["ordK"], k, fmt_list(Kd["sizes"]), Kd["closed"]))
            continue
        Kel = closure([[x - 1 for x in g] for g in Kd["gens"]], n2) if Kd["gens"] else np.arange(n2, dtype=np.int16)[None, :]
        if Kel.shape[0] != Kd["ordK"]:
            sys.exit("K 의 위수가 GAP 과 다름 (ci=%d kk=%d)" % (Kd["ci"], Kd["kk"]))
        orb = [o - 1 for o in Kd["orb"]]
        # K-궤도가 GAP 의 것과 같은지: K 의 원소가 점을 궤도 안에서만 옮기고 궤도 안의 모든 점이 한 군(K)의 궤도에 든다
        orb_arr = np.array(orb, dtype=np.int16)
        if not (orb_arr[Kel] == orb_arr[None, :]).all():
            sys.exit("K 가 GAP 의 K-궤도를 보존하지 않음 (kk=%d)" % Kd["kk"])
        seen = {}
        for x in range(n2):
            seen[x] = set(int(v) for v in np.unique(Kel[:, x]))
        for x in range(n2):
            if len(seen[x]) != Counter(orb)[orb[x]]:
                sys.exit("K-궤도 크기가 GAP 의 것과 다름 (kk=%d)" % Kd["kk"])
        lab = components(G, orb, k)
        ident = np.arange(k, dtype=np.int16)[None, :]
        disc = (lab == ident).all(axis=1)
        D = int(disc.sum())
        if D < Kd["ordK"] or (D - Kd["ordK"]) % Kd["ordK"]:
            sys.exit("이산 원소의 수가 |K| 의 배수가 아님 (kk=%d: D=%d, |K|=%d)" % (Kd["kk"], D, Kd["ordK"]))
        nDisc = (D - Kd["ordK"]) // Kd["ordK"]
        if (nDisc == 0) != bool(Kd["closed"]):
            sys.exit("닫힘 판정이 GAP 과 다름 (kk=%d)" % Kd["kk"])
        nd = lab[~disc]
        if nd.shape[0]:
            keys = pack(nd.astype(np.int64))
            uk = np.unique(keys)
            distinct = unpack(uk, k)
        else:
            distinct = np.zeros((0, k), dtype=np.int16)
        mins = minimal_partitions(distinct, k) if distinct.shape[0] else distinct
        line = "C %d %d %d %d %s %d %d %d" % (Kd["ci"], Kd["kk"], Kd["ordK"], k, fmt_list(Kd["sizes"]), Kd["closed"], nDisc, mins.shape[0])
        for p in mins:
            line += " " + fmt_list(p + 1)
        lines.append(line)
        if Kd["kk"] in dump["X"]:
            nchk += 1
            if intlist(line) != dump["X"][Kd["kk"]]:
                nbad += 1
                print("# 같은 세션의 GAP 줄과 다름: ci=%d kk=%d |K|=%d k=%d" % (Kd["ci"], Kd["kk"], Kd["ordK"], k), file=sys.stderr)
        info[Kd["kk"]] = dict(ordK=Kd["ordK"], k=k, sizes=Kd["sizes"], closed=Kd["closed"], nDisc=nDisc, parts=[tuple(int(v) + 1 for v in p) for p in mins],
                              distinct=int(distinct.shape[0]))
        if progress:
            print("#   ci=%d kk=%d |K|=%d k=%d 닫힘=%d 서로 다른 분할 %d개 -> 가장 고운 것 %d개 (%.1f초)" % (
                Kd["ci"], Kd["kk"], Kd["ordK"], k, Kd["closed"], distinct.shape[0], mins.shape[0], time.time() - t1), file=sys.stderr)
    nskip = sum(1 for ln in lines if ln.endswith(" skip"))
    print("# m=%d ci=%d |A|=%d |Gamma|=%d: K 줄 %d개(분할 없이 건너뜀 %d개), 같은 세션의 GAP 줄과 견준 K %d개, 다른 것 %d개" % (
        dump["m"], dump["ci"], dump["order"], dump["gorder"], len(lines), nskip, nchk, nbad), file=sys.stderr)
    if nbad:
        sys.exit("GAP 의 MergeData 와 어긋남")
    return lines, info, nchk


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dumps", nargs="+")
    ap.add_argument("--out")
    ap.add_argument("--skip-above", type=int, default=None)
    ap.add_argument("--quiet", action="store_true", help="K 마다 적는 진행 줄을 적지 않는다")
    ap.add_argument("--compare-export", action="append", default=[], help="합친 블록을 이 내보내기 파일의 같은 머리줄의 블록과 견준다(여러 번 줄 수 있다)")
    a = ap.parse_args()
    outs = []
    tot = 0
    for path in a.dumps:
        for d in parse_dump(path):
            lines, info, nchk = process(d, a.skip_above, progress=not a.quiet)
            tot += nchk
            outs.append((d, lines))
    f = open(a.out, "w", encoding="utf-8") if a.out else sys.stdout
    for d, lines in outs:
        f.write("# EXPORT ci=%d |A|=%d sizes=%s\n" % (d["ci"], d["order"], fmt_list(d["sizes"])))
        for ln in lines:
            f.write(ln + "\n")
    if a.out:
        f.close()
    print("# 같은 세션의 GAP MergeData 와 줄 전체가 같은 K: %d개(어긋나면 멈춘다)" % tot, file=sys.stderr)
    if a.compare_export:
        stored = {}
        for path in a.compare_export:
            stored.update(export_blocks(path))
        same = diff = absent = 0
        for d, lines in outs:
            head = "# EXPORT ci=%d |A|=%d sizes=%s" % (d["ci"], d["order"], fmt_list(d["sizes"]))
            if head not in stored:
                absent += 1
            elif stored[head] == lines:
                same += 1
                print("# 내보내기의 블록과 K 줄 %d개가 줄 하나하나 같음: m=%d ci=%d |A|=%d" % (len(lines), d["m"], d["ci"], d["order"]), file=sys.stderr)
            else:
                diff += 1
                print("# 내보내기의 블록과 다름: m=%d ci=%d |A|=%d" % (d["m"], d["ci"], d["order"]), file=sys.stderr)
        print("# 내보내기와 견줌: 같은 블록 %d개, 다른 블록 %d개, 머리줄이 같은 블록이 없어 견주지 않은 덤프 %d개" % (same, diff, absent), file=sys.stderr)
        if diff:
            sys.exit("내보내기의 블록과 다름")


if __name__ == "__main__":
    main()
