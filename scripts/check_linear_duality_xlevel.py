# scripts/check_linear_duality_xlevel.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (15). check_linear_gl_duality.g가 쓴 쌍대 대응 파일(옵션 OUTFILE의 "DUAL := [...];")과
# check_linear_m5_xlevel.g의 로그("X5 류 번호 |Y|=.. k=.. |N/Y|=.. D=.. cX=.." 줄)를 읽어
#  - 닫힌 류의 쌍대가 닫힌 류인지,
#  - 쌍대 류끼리 |N/Y|와 구별수 D가 같은지,
#  - 자기쌍대인 닫힌 류가 몇 개인지
# 를 센다. 선택 인자 --ids 에 류 번호를 주면 그 류의 쌍대 번호와 D를 한 줄씩 낸다.
# 쓰는 법: python3 -I scripts/check_linear_duality_xlevel.py 쌍대파일 xlevel로그 [xlevel로그 ...] [--ids 118,233,464]
import argparse
import os
import re
import sys


def read_dual(path):
    s = open(path, encoding="utf-8").read()
    m = re.search(r"DUAL := \[(.*?)\];", s, re.S)
    if not m:
        sys.exit("DUAL := [...]; 를 찾지 못했다: " + os.path.basename(path))
    return [int(x) for x in m.group(1).replace("\n", " ").split(",")]


def read_xlevel(path):
    d = {}
    mcap = None
    pat = re.compile(r"X5 류 (\d+) \|Y\|=(\d+) k=(\d+) \|N/Y\|=(\d+) D=(\d+) cX=(\d+)")
    pat_end = re.compile(r"X5 끝: MCAP=(\d+)")
    for line in open(path, encoding="utf-8"):
        m = pat.match(line)
        if m:
            i, y, k, ny, dd, cx = (int(x) for x in m.groups())
            d[i] = (y, k, ny, dd, cx)
        m = pat_end.match(line)
        if m:
            mcap = int(m.group(1))
    return d, mcap


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dualfile")
    ap.add_argument("xlevel", nargs="+")
    ap.add_argument("--ids", default="")
    a = ap.parse_args()
    dual = read_dual(a.dualfile)
    ids = [int(x) for x in a.ids.split(",") if x.strip()]
    for path in a.xlevel:
        x, mcap = read_xlevel(path)
        closed = sorted(x)
        cs = set(closed)
        print("DX MCAP =", mcap, ": 닫힌 류", len(closed), "개")
        not_closed = [i for i in closed if dual[i - 1] not in cs]
        both = [i for i in closed if dual[i - 1] in cs]
        mism_d = [(i, dual[i - 1]) for i in both if x[i][3] != x[dual[i - 1]][3]]
        mism_n = [(i, dual[i - 1]) for i in both if x[i][2] != x[dual[i - 1]][2]]
        mism_y = [(i, dual[i - 1]) for i in both if x[i][0] != x[dual[i - 1]][0]]
        selfd = [i for i in closed if dual[i - 1] == i]
        print("DX   쌍대가 닫힌 류가 아닌 류:", len(not_closed), "개")
        print("DX   자기쌍대인 닫힌 류:", len(selfd), "개, 쌍 (쌍대가 다른 류끼리):", (len(both) - len(selfd)) // 2, "쌍")
        print("DX   쌍대 류끼리 |Y|가 다른 쌍의 류:", len(mism_y), "개, |N/Y|가 다른 류:", len(mism_n), "개, D가 다른 류:", len(mism_d), "개")
        cnt = {}
        for i in closed:
            cnt[x[i][3]] = cnt.get(x[i][3], 0) + 1
        print("DX   D의 분포:", sorted(cnt.items()))
        for i in ids:
            if i in x and dual[i - 1] in x:
                j = dual[i - 1]
                print("DX   류", i, "|Y|=", x[i][0], "k=", x[i][1], "D=", x[i][3], " 쌍대", j, "|Y|=", x[j][0], "k=", x[j][1], "D=", x[j][3])
            elif i in x:
                print("DX   류", i, "의 쌍대", dual[i - 1], "는 닫힌 류 목록에 없다")


if __name__ == "__main__":
    main()
