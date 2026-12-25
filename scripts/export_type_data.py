#!/usr/bin/env python3
"""
export_type_data.py
===================
닫힌 군 H <= B_n 마다 (n, 류 번호, 상태, m, 열 h_1..h_n, K 의 생성원)을 GAP 이 읽는 파일로 내보낸다.
`scripts/check_type_level_status.g` 가 이 파일을 읽어, H 의 닫힘과 나타남을 B_n 이 아니라 유형 (A_mu, K) 만 보고 가려서
표의 상태와 견준다(노트 `2026-11-12_stabilizer_types.md` 3절 "일반 n (5)"의 정리 E 의 점검).

  T = H ∩ Z_2^n, m = n - dim T, 열 h_i ∈ F_2^m, K = H 가 F_2^m 위에 하는 아핀 작용의 상.
  analyze_absent_reduction.analyse_class 가 이 값을 구한다(꼭짓점 2^n 개 위의 H 전체를 만든다).

대상: n = 2..6 의 닫힌 류(상태 present 또는 absent) 전부와 n = 7 의 안 나타나는 류 전부(공개 표에는 이것만 있다),
      그 가운데 변수를 모두 쓰는 류(열이 모두 0 이 아닌 류)만.
출력 한 줄(GAP 문법): [n, j, "상태", m, [h_1, .., h_n], [[K 생성원 1 의 상(1부터 시작하는 점 번호) ...], ...]],

사용: python3 -I scripts/export_type_data.py --pipe 작업폴더 --n7 notes/stabilizer_types_n7_closed_absent.tsv --out 출력.g [--nmax 6]
      (작업폴더 = scripts/run_bn_class_pipeline.sh 의 작업 폴더. classes_n2.tsv .. classes_n6.tsv 가 있다)
시간은 n <= 6 이 수 분이다(군을 모두 만든다).

2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bn_class_io import read_rows
from np_cegar import Cube
from analyze_absent_reduction import analyse_class


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pipe", required=True)
    ap.add_argument("--n7", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nmax", type=int, default=7)
    args = ap.parse_args()
    cnt = Counter()
    with open(args.out, "w", encoding="utf-8") as out:
        out.write("# scripts/export_type_data.py 가 만든 파일: [n, j, 상태, m, 열, K 생성원(점 번호 1..2^m)]\n")
        out.write("TYPEDATA := [\n")
        first = True
        for n in range(2, args.nmax + 1):
            path = os.path.join(args.pipe, "classes_n%d.tsv" % n) if n <= 6 else args.n7
            cube = Cube(n)
            for (j, order, k, status, ng, vals, line) in read_rows(path):
                if status not in ("present", "absent"):
                    continue
                r = analyse_class(cube, n, order, k, ng, vals)
                if not r["essential"]:
                    continue
                if not (r["ok_k"] and r["ok_order"]):
                    print("경고: 표와 어긋남 n=%d j=%d" % (n, j), file=sys.stderr)
                perms = [[int(x) + 1 for x in kp] for kp in r["kperms"]]
                rec = "[%d, %d, \"%s\", %d, %s, %s]" % (n, j, status, r["m"], str(list(r["cols"])), str(perms))
                out.write(("" if first else ",\n") + rec)
                first = False
                cnt[(n, status)] += 1
        out.write("\n];\n")
    for key in sorted(cnt):
        print("n=%d %s: %d" % (key[0], key[1], cnt[key]))
    print("합계", sum(cnt.values()))


if __name__ == "__main__":
    main()
