#!/usr/bin/env python3
# scripts/check_linear_direct_cert.py (Claude가 쓴 코드이고 저자 검토 전이다)
#
# 텐서 꼴 H = Y (x) GL(W)(Y <= GL(X), X = F_2^m, W = F_2^w, m != w)의 색칠 증명서(노트 3절 (23)의 (14)의 보조정리 CT)를 찾는다(노트 (15)).
# scripts/check_linear_xlevel.py와 달리 보조정리 E(뫼비우스 반전의 다항식)를 쓰지 않고 V = X (x) W = F_2^(m w)의 모든 점을 훑어
# M[i][a][b] = #{v : v의 H-궤도 = a, u_i + v의 H-궤도 = b}(u_i는 궤도 i의 점)를 직접 센다. 그래서 m w <= 20쯤까지 되고(w = 4, m = 5에서 점 2^20개) 보조정리 E와 독립인 점검이다.
#   증명서: 궤도 색칠 psi에서 프로파일 정련(색 분할에서 시작해 "현재 분할의 두 부류 쌍마다 센 값"이 같은 궤도끼리 모은다)을 더 나뉘지 않을 때까지 되풀이해 안정 분할 P를 얻는다.
#   (나) P의 부류가 모두 궤도 하나이면(이산) Stab_G(chi) = H이다. (다) 차원 1인 부분공간의 궤도(Seg)가 P의 부류 안에서 다른 궤도와 섞이지 않고 Stab_GL(X)(Psi) = Y이면(X-좋음) Stab_G(chi) = H이다.
#   X-좋음은 차원 1..MCAP의 부분공간과 그 포함 관계의 그래프(색: (차원, psi의 색))의 자기동형군 위수가 |Y|인지 pynauty로 센다(PG(m-1,2)의 사영 기하의 기본정리로 이 자기동형군은 GL(m,2) 안의 안정자군이다).
#   프로파일은 64비트 무작위 가중 합의 해시로 비교한다(같은 프로파일은 같은 해시이므로 "이산"과 "Seg 분리"의 결론은 해시 충돌에 틀리지 않는다; 충돌은 증명서를 놓치게만 한다).
#   색칠은 k <= 16이면 2색을 전수, 아니면 무작위(색 수 2..MAXD, 색마다 TRIALS번)로 찾고 처음 찾은 증명서에서 멈춘다.
# 입력: scripts/export_linear_classes_orbits.g가 MCAP = min(m, w)(w > m이면 m)로 내보낸 파일. m은 벡터 부호의 비트 수에서 읽는다.
# 사용법: python3 -I scripts/check_linear_direct_cert.py <내보낸 파일> <w> [--maxd 3] [--trials 300] [--seed 1] [--ids <번호 파일>] [--dump-colour]
#   --dump-colour는 찾은 색칠을 줄 끝에 적는다(scripts/check_linear_gstab_nauty.py verify가 G 안에서 다시 센다). pynauty가 필요하다.
# 출력 줄: CERT 류 <번호> |Y|=<위수> k=<궤도 수> 증명서: <이산|Seg><색 수>색 | 없음(...)  <초>  [색칠=[...]], 끝 줄 CERT 요약.
import argparse
import itertools
import re
import sys
import time

import numpy as np
import pynauty


def parse(fn):
    vec = {}
    subs = {}
    classes = []
    glorder = None
    cur = None
    for line in open(fn, encoding="utf-8"):
        t = line.split()
        if not t:
            continue
        if t[0] == "VEC":
            vec[int(t[1])] = int(t[2])
        elif t[0] == "SUB":
            subs[int(t[1])] = (int(t[2]), [int(x) for x in re.findall(r"\d+", line.split(None, 3)[3])])
        elif t[0] == "GLORDER":
            glorder = int(t[1])
        elif t[0] == "CLASS":
            m = re.match(r"CLASS (\d+) \|Y\|=(\d+) k=(\d+)", line)
            cur = {"idx": int(m.group(1)), "ordY": int(m.group(2)), "k": int(m.group(3)), "orbs": []}
            classes.append(cur)
        elif t[0] == "ORB":
            cur["orbs"].append([int(x) for x in re.findall(r"\d+", line[3:])])
    return vec, subs, classes, glorder


def build_V(vec, subs, m, w):
    """V = (F_2^m)^w의 점을 w개의 열(각 m비트)을 이어 붙인 정수로 둔다. 반환: 점 수, sid[v](col(v)의 부분공간 번호 0-기준, v = 0은 -1), first[s](col(v) = s인 첫 v)"""
    n = 1 << (m * w)
    v = np.arange(n, dtype=np.int64)
    cols = [(v >> (m * j)) & ((1 << m) - 1) for j in range(w)]
    mask = np.zeros(n, dtype=np.int64)
    for r in range(1, w + 1):
        for S in itertools.combinations(range(w), r):
            e = np.zeros(n, dtype=np.int64)
            for j in S:
                e ^= cols[j]
            mask |= np.int64(1) << e
    mask &= ~np.int64(1)
    nsub = len(subs)
    smask = np.zeros(nsub, dtype=np.int64)
    for s in range(nsub):
        mm = 0
        for x in subs[s + 1][1]:
            mm |= 1 << vec[x]
        smask[s] = mm
    order = np.argsort(smask)
    sm = smask[order]
    pos = np.minimum(np.searchsorted(sm, mask), nsub - 1)
    ok = sm[pos] == mask
    ok[0] = True
    assert ok.all(), "열공간이 목록에 없는 점이 있다(차원 상한이 min(m, w)보다 작다)"
    sid = order[pos].astype(np.int64)
    sid[0] = -1
    first = np.full(nsub, -1, dtype=np.int64)
    uq, idx = np.unique(sid[1:], return_index=True)
    first[uq] = idx + 1
    return n, sid, first


def class_M(cls, nsub, subs, n, sid, first):
    k = cls["k"]
    osub = np.full(nsub, -1, dtype=np.int64)
    for i, o in enumerate(cls["orbs"]):
        for s in o:
            osub[s - 1] = i
    assert (osub >= 0).all()
    lab = np.full(n, -1, dtype=np.int64)
    lab[1:] = osub[sid[1:]]
    vv = np.arange(1, n, dtype=np.int64)
    a_all = lab[1:]
    M = np.zeros((k, k, k), dtype=np.int64)
    for i, o in enumerate(cls["orbs"]):
        u = int(first[o[0] - 1])
        b = lab[vv ^ u]
        ok = b >= 0
        M[i] = np.bincount(a_all[ok] * k + b[ok], minlength=k * k).reshape(k, k)
    orbdim = np.array([subs[o[0]][0] for o in cls["orbs"]], dtype=np.int64)
    return M, osub, orbdim


def refine(M, colour, rng_hash):
    _, cell = np.unique(colour, return_inverse=True)
    cell = cell.ravel()
    Mu = M.view(np.uint64)
    while True:
        nc = int(cell.max()) + 1
        R = rng_hash.integers(0, 2**62, size=(nc, nc), dtype=np.int64).astype(np.uint64) * np.uint64(2) + np.uint64(1)
        Rm = R[cell][:, cell]
        prof = (Mu * Rm[None, :, :]).sum(axis=(1, 2), dtype=np.uint64)
        key = np.stack([cell.astype(np.uint64), prof], axis=1)
        _, new = np.unique(key, axis=0, return_inverse=True)
        new = new.ravel()
        if int(new.max()) + 1 == nc:
            return cell
        cell = new


def make_incidence(subs):
    nsub = len(subs)
    sets = [frozenset(subs[s + 1][1]) for s in range(nsub)]
    dims = [subs[s + 1][0] for s in range(nsub)]
    adj = {s: [] for s in range(nsub)}
    for a in range(nsub):
        for b in range(nsub):
            if dims[b] == dims[a] + 1 and sets[a] < sets[b]:
                adj[a].append(b)
    return adj, dims


def xgood(colour_of_sub, adj, dims, ordY):
    groups = {}
    for s in range(len(dims)):
        groups.setdefault((dims[s], int(colour_of_sub[s])), set()).add(s)
    g = pynauty.Graph(len(dims), directed=False, adjacency_dict=adj, vertex_coloring=list(groups.values()))
    gens, g1, g2, orbs, no = pynauty.autgrp(g)
    size = int(round(g1 * 10 ** g2))  # grpsize1 * 10^grpsize2; 위수가 2^53 아래이면 정확하다(여기서는 |GL(m,2)| 이하)
    return size == ordY, size


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("export")
    ap.add_argument("w", type=int)
    ap.add_argument("--maxd", type=int, default=3)
    ap.add_argument("--trials", type=int, default=300)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--ids", default=None)
    ap.add_argument("--dump-colour", action="store_true")
    a = ap.parse_args()
    filt = set(int(x) for x in open(a.ids).read().split()) if a.ids else None
    vec, subs, classes, glorder = parse(a.export)
    nsub = len(subs)
    m = max(vec.values()).bit_length()
    maxdim = max(d for d, _ in subs.values())
    print("CERT m=%d w=%d 부분공간 %d개(차원<=%d) |GL|=%s 류 %d개" % (m, a.w, nsub, maxdim, glorder, len(classes)), flush=True)
    t0 = time.time()
    n, sid, first = build_V(vec, subs, m, a.w)
    print("CERT V의 점 %d개" % n, flush=True)
    adj, dims = make_incidence(subs)
    ok, size = xgood([0] * nsub, adj, dims, glorder)
    print("CERT 점검 자명 색칠의 안정자군 위수 %d (GL의 위수 %s) %s" % (size, glorder, "일치" if ok else "불일치!"), flush=True)
    summary = {}
    for cls in classes:
        if filt is not None and cls["idx"] not in filt:
            continue
        t1 = time.time()
        k = cls["k"]
        rng = np.random.default_rng([a.seed, cls["idx"]])
        rng_hash = np.random.default_rng([a.seed, cls["idx"], 1])
        M, osub, orbdim = class_M(cls, nsub, subs, n, sid, first)
        found = None
        cert_colour = None
        tried = 0
        for d in range(2, a.maxd + 1):
            if k <= 16 and d == 2:
                cand = (np.array(c, dtype=np.int64) for c in itertools.product([0, 1], repeat=k))
            else:
                cand = (rng.integers(0, d, size=k) for _ in range(a.trials))
            for colour in cand:
                tried += 1
                if len(np.unique(colour)) < d:
                    continue
                cell = refine(M, colour, rng_hash)
                nc = int(cell.max()) + 1
                if nc == k:
                    found = ("이산", d)
                    cert_colour = colour
                    break
                mixed = False
                for p in range(nc):
                    dm = orbdim[cell == p]
                    if (dm == 1).any() and (dm >= 2).any():
                        mixed = True
                        break
                if mixed:
                    continue
                good, size = xgood(colour[osub], adj, dims, cls["ordY"])
                if good:
                    found = ("Seg", d)
                    cert_colour = colour
                    break
            if found:
                break
        res = found[0] + str(found[1]) + "색" if found else "없음(색 %d까지, 시도 %d)" % (a.maxd, tried)
        extra = (" 색칠=" + str([int(x) for x in cert_colour])) if (found and a.dump_colour) else ""
        print("CERT 류 %d |Y|=%d k=%d 증명서: %s%s" % (cls["idx"], cls["ordY"], k, res, extra), flush=True)
        key = res if found else "없음"
        summary[key] = summary.get(key, 0) + 1
    print("CERT 요약", sorted(summary.items()), flush=True)


if __name__ == "__main__":
    main()
