#!/usr/bin/env python3
"""
check_dump_vs_bn_side.py
========================
유형 쪽 덤프(scripts/dump_absent_types.g 의 T 줄)가 낸 안 나타나는 유형의 모양을, B_n 쪽에서 따로 센 값(notes/extract_absent_types_output.txt 의 류 줄)과 견준다.
B_n 쪽: scripts/extract_absent_types.py 가 B_n 의 부분군 류에서 직접 뽑은 (n, m) 별 안 나타나는 류마다 모양 키 = (|A_mu|, A 궤도 크기, |K|, k, K 궤도 크기).
유형 쪽: 덤프의 T 줄에서 같은 키 (|A|, [A 의 0 아닌 벡터 위 궤도 크기], |K|, k, [K-궤도 크기]).
두 쪽의 키 다중집합이 같으면 "같음"을 출력하고 종료 코드 0, 다르면 차이를 출력하고 1. 모양 키는 불변량일 뿐이라 같은 키가 같은 유형이라는 보장은 없다(같음은 필요조건).

사용: python3 -I scripts/check_dump_vs_bn_side.py --dump 덤프[.gz] --extract notes/extract_absent_types_output.txt --n 7 --m 5 [--sample 이름]
  --sample 이름: 덤프가 여러 표본을 이어 붙인 것이면 "# SAMPLE 이름" 줄 뒤부터 다음 "# SAMPLE" 줄 전까지만 읽는다.
2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import ast
import gzip
import re
import sys
from collections import Counter


def read_lines(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8") as f:
        return f.read().splitlines()


def parse_lists(s):
    """공백으로 나눈 줄에서 '[...]' 목록과 정수를 차례로 뽑는다."""
    return re.findall(r"\[[^\]]*\]|\S+", s)


def dump_keys(path, m, sample):
    keys = []
    on = sample is None
    for line in read_lines(path):
        if line.startswith("# SAMPLE"):
            if sample is not None:
                on = line.split()[2] == sample
            continue
        if not on or not line.startswith("T "):
            continue
        tok = parse_lists(line)
        # T m ci |A| kk |K| k [K궤도] |N| [A궤도] [Gamma 생성원] [K 생성원]
        mm, ci, A, kk, K, k = (int(x) for x in tok[1:7])
        korb = tuple(ast.literal_eval(tok[7]))
        aorb = tuple(ast.literal_eval(tok[9]))
        if mm != m:
            continue
        keys.append((A, aorb, K, k, korb))
    return keys


def bn_keys(path, n, m):
    keys = []
    pat = re.compile(r"n=(\d+) j=\d+ m=(\d+) \|A_mu\|=(\d+) A궤도=(\[[^\]]*\]) \|K\|=(\d+) k=(\d+) K궤도=(\[[^\]]*\])")
    for line in read_lines(path):
        r = pat.search(line)
        if not r:
            continue
        nn, mm = int(r.group(1)), int(r.group(2))
        if nn != n or mm != m:
            continue
        keys.append((int(r.group(3)), tuple(ast.literal_eval(r.group(4))), int(r.group(5)), int(r.group(6)), tuple(ast.literal_eval(r.group(7)))))
    return keys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", required=True)
    ap.add_argument("--extract", required=True)
    ap.add_argument("--n", type=int, required=True)
    ap.add_argument("--m", type=int, required=True)
    ap.add_argument("--sample", default=None)
    args = ap.parse_args()
    a = Counter(dump_keys(args.dump, args.m, args.sample))
    b = Counter(bn_keys(args.extract, args.n, args.m))
    print("유형 쪽(덤프) 안 나타나는 유형 %d개, 모양 키 %d가지" % (sum(a.values()), len(a)))
    print("B_n 쪽(n=%d, m=%d) 안 나타나는 류 %d개, 모양 키 %d가지" % (args.n, args.m, sum(b.values()), len(b)))
    for key in sorted(set(a) | set(b)):
        print("  유형 쪽 %2d, B_n 쪽 %2d  |A|=%d A궤도=%s |K|=%d k=%d K궤도=%s%s" % (
            a.get(key, 0), b.get(key, 0), key[0], list(key[1]), key[2], key[3], list(key[4]),
            "" if a.get(key, 0) == b.get(key, 0) else "   <-- 다름"))
    if a == b:
        print("같음: 두 쪽의 모양 키 다중집합이 일치한다.")
        return 0
    print("다름: 두 쪽의 모양 키 다중집합이 일치하지 않는다.")
    return 1


if __name__ == "__main__":
    sys.exit(main())
