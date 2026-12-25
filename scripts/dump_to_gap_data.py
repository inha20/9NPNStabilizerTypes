#!/usr/bin/env python3
r"""
dump_to_gap_data.py
===================
scripts/dump_absent_types.g 의 덤프(안 나타나는 유형마다 Gamma 와 K 의 생성원)와 scripts/compare_c_distinguishing.py --save 의 분할 자료(유형마다 D 와 c)를
합쳐 GAP 이 읽는 한 파일로 쓴다: TYPEDATA := [ rec(i, m, A, Ksz, k, D, c, gg, kg), ... ];  (gg = Gamma 의 생성원, kg = K 의 생성원; 점 1..2^m 위의 순열의 상 목록).
유형의 순서는 두 입력이 같다고 보고 (m, |A|, |K|, k)가 맞는지 단언한다.

사용: python3 -I scripts/dump_to_gap_data.py --dump notes/dump_absent_types_output.txt.gz --parts notes/compare_c_distinguishing_parts.jsonl.gz --out 파일.g
2026-12-25. Claude 가 쓴 코드이고 저자 검토 전이다.
"""
import argparse
import gzip
import importlib.util
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", nargs="+", required=True)
    ap.add_argument("--parts", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    cmpm = _load("compare_c_distinguishing")
    types = cmpm.read_dump(args.dump)
    types.sort(key=lambda t: (t["m"], t["A"], t["ci"], t["kk"]))
    op = gzip.open if args.parts.endswith(".gz") else open
    recs = {}
    for line in op(args.parts, "rt", encoding="utf-8"):
        r = json.loads(line)
        recs[(r["m"], r["ci"], r["A"], r["kk"])] = r
    out = []
    for i, t in enumerate(types):
        r = recs[(t["m"], t["ci"], t["A"], t["kk"])]
        assert (t["m"], t["A"], t["Ksz"], t["k"]) == (r["m"], r["A"], r["Ksz"], r["k"]), i
        out.append("rec(i:=%d,m:=%d,A:=%d,Ksz:=%d,k:=%d,D:=%d,c:=%d,gg:=%s,kg:=%s)"
                   % (i, t["m"], t["A"], t["Ksz"], t["k"], r["D"], r["c"], json.dumps(t["ggens"]), json.dumps(t["kgens"])))
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("TYPEDATA := [\n" + ",\n".join(out) + "\n];\n")
    print("유형", len(out), "개를 썼다:", args.out)


if __name__ == "__main__":
    sys.exit(main())
