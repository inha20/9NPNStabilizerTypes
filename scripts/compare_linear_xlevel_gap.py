#!/usr/bin/env python3
# scripts/compare_linear_xlevel_gap.py (Claude가 쓴 코드이고 저자 검토 전이다)
#
# scripts/check_linear_xlevel.py가 X의 부분공간 격자만으로 찾은 색칠 증명서와, scripts/search_linear_b6.g(방법 YZ)가
# GL(m w, 2) 안에서 GAP으로 센 값(|N/H|, D_lin, c_lin)을 류마다 견준다(노트 3절 (23)의 (14)).
# 증명서가 s색이면 c_lin <= s여야 하고, GAP이 센 D_lin은 T 안의 구별수 D_T 이상이어야 하며, GAP의 |N/H|는 T 안의 |N/Y| 이상이어야 한다.
# 어긋나면 "모순"으로 센다. GAP의 c가 증명서의 색 수보다 작거나 증명서가 없는 류는 모순이 아니고 "증명서가 약한 류"로 따로 센다
# (증명서는 한 방향이다: 못 찾았다고 c가 크다는 뜻이 아니다).
#
# 입력 (모두 읽기만 한다):
#   <내보낸 파일>   scripts/export_linear_u_orbits.g의 출력(UD = m이고 MCAP = min(m, w))
#   <증명서 출력>   python3 -I scripts/check_linear_xlevel.py run <내보낸 파일> <m> <2^w>의 출력(류마다 한 줄이 있는 꼴; --summary를 주지 않은 것)
#   <GAP 출력>      "YZ<m><w>|Y|=<위수>#<번호> |H|=.. k=.. 궤도크기=[ .. ] |N/H|=.. D=.. c=.." 줄을 담은 파일
#                   (예: notes/search_linear_yz_shapes_output.txt). 줄의 "|Y|"는 GAP이 고른 대표 군의 위수이고 닫힘의 위수가 아니다.
#   <절 문자열>     (선택) "## "로 시작하는 줄에 이 문자열이 든 절의 줄만 쓴다(절은 다음 "## " 줄에서 끝난다). 같은 류가 두 절에 다른 값으로 나오면(노트의 (4, 2)의 절 B와 절 D)
#                   짝이 하나로 정해지지 않아 그 류를 짝짓지 않으므로 한 번에 한쪽만 고르는 문자열을 준다(예: "(m, w) = (4, 2), NTONLY"와 "절 D").
# 류의 짝짓기는 (|H| / |GL(w,2)|, 크기를 정렬한 H-궤도 크기 목록)이 같은 것끼리 한다. 짝이 하나로 정해지지 않으면 알린다.
#
# 사용법: python3 -I scripts/compare_linear_xlevel_gap.py <내보낸 파일> <증명서 출력> <m> <w> <GAP 출력> [<절 문자열>]
import math
import re
import sys
from collections import defaultdict, Counter


def load_export(path, w):
    dims = {}
    classes = []
    cur = None
    q = 1 << w
    for line in open(path, encoding="utf-8"):
        if line.startswith("SUB "):
            parts = line.split(" ", 3)
            dims[int(parts[1])] = int(parts[2])
        mt = re.match(r"CLASS (\d+) \|Y\|=(\d+) k=(\d+) \|N/Y\|=(\d+) D=(\d+)", line)
        if mt:
            cur = dict(id=int(mt[1]), Y=int(mt[2]), k=int(mt[3]), nh=int(mt[4]), D=int(mt[5]), orbs=[])
            classes.append(cur)
        elif line.startswith("ORB ") and cur is not None:
            cur["orbs"].append([int(x) for x in re.findall(r"\d+", line[4:])])

    def sigma(d):
        r = 1
        for i in range(d):
            r *= q - (1 << i)
        return r

    for c in classes:
        c["sizes"] = tuple(sorted(len(o) * sigma(dims[o[0]]) for o in c["orbs"]))
    return classes


def load_certificates(path):
    res = {}
    for line in open(path, encoding="utf-8"):
        # "N색 이하 증명서 없음" 줄을 먼저 가린다(아래 패턴의 "N색 이하 증명서"와 겹친다)
        mt = re.match(r"류 (\d+) \|Y\|=(\d+) k=(\d+) \|N/Y\|=(\d+) D=(\d+): \d색 이하 증명서 없음", line)
        if mt:
            res[int(mt[1])] = (None, "없음")
            continue
        mt = re.match(r"류 (\d+) \|Y\|=(\d+) k=(\d+) \|N/Y\|=(\d+) D=(\d+): (\d)색 (\S+) 증명서", line)
        if mt:
            res[int(mt[1])] = (int(mt[6]), mt[7])
    return res


def load_gap(path, tag, section):
    out = []
    in_section = section is None
    for line in open(path, encoding="utf-8"):
        if line.startswith("## "):
            in_section = section is None or section in line
            continue
        if not in_section:
            continue
        mt = re.search(r"YZ%s\|Y\|=(\d+)#\d+ \|H\|=(\d+) k=(\d+) 궤도크기=\[ ([0-9, ]+) \] \|N/H\|=(\d+) D=(\w+) c=(\w+)" % tag, line)
        if mt:
            sizes = tuple(sorted(int(x) for x in mt[4].split(",")))
            out.append(dict(H=int(mt[2]), k=int(mt[3]), sizes=sizes, nh=int(mt[5]), D=mt[6], c=mt[7], nt=("N은T안" in line)))
    return out


def main():
    if len(sys.argv) not in (6, 7):
        print(__doc__ if __doc__ else "사용법은 파일 머리말 참조")
        sys.exit(2)
    export, certfile, m, w, gapfile = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    section = sys.argv[6] if len(sys.argv) == 7 else None
    glw = math.prod((1 << w) - (1 << i) for i in range(w))
    classes = load_export(export, w)
    cert = load_certificates(certfile)
    gap = load_gap(gapfile, "%d%d" % (m, w), section)
    index = defaultdict(list)
    for r in gap:
        if r["H"] % glw != 0:
            continue
        index[(r["H"] // glw, r["sizes"])].append(r)
    print("# 비교: 내보낸 류 %d개, 증명서 줄 %d개, GAP 줄 %d개 (m = %d, w = %d)" % (len(classes), len(cert), len(gap), m, w))
    matched = 0
    contra = []
    weak = []
    problems = []
    nh_bigger = []
    stats = Counter()
    for c in classes:
        key = (c["Y"], c["sizes"])
        lines = index.get(key, [])
        # 같은 류가 두 번 나오면(예: c를 세지 않은 줄과 센 줄) c가 숫자인 줄을 먼저 쓴다
        lines = sorted(lines, key=lambda r: (not r["c"].isdigit(), 0))
        if len(lines) == 0:
            problems.append((c["id"], "GAP 줄 없음"))
            continue
        if len(lines) > 1 and not all(r["nh"] == lines[0]["nh"] and r["D"] == lines[0]["D"] and (r["c"] == lines[0]["c"] or not r["c"].isdigit()) for r in lines):
            problems.append((c["id"], "GAP 줄이 여럿이고 값이 다르다"))
            continue
        r = lines[0]
        matched += 1
        pc = cert.get(c["id"], (None, "증명서 줄 없음"))[0]
        gc = int(r["c"]) if r["c"].isdigit() else None
        gd = int(r["D"]) if r["D"].isdigit() else None
        stats[(c["D"], r["D"], pc, gc)] += 1
        bad = []
        if pc is not None and gc is not None and gc > pc:
            bad.append("GAP의 c = %d가 증명서의 색 수 %d보다 크다" % (gc, pc))
        if gd is not None and gd < c["D"]:
            bad.append("GAP의 D = %d가 T 안의 D_T = %d보다 작다" % (gd, c["D"]))
        if r["nh"] < c["nh"]:
            bad.append("GAP의 |N/H| = %d가 |N/Y| = %d보다 작다" % (r["nh"], c["nh"]))
        if bad:
            contra.append((c["id"], bad))
        if gc is not None and (pc is None or pc > gc):
            weak.append((c["id"], c["Y"], c["k"], c["nh"], c["D"], pc, gd, gc))
        if r["nh"] > c["nh"]:
            nh_bigger.append((c["id"], c["Y"], c["nh"], r["nh"]))
    print("# 짝지은 류 %d개 / %d개" % (matched, len(classes)))
    nogap = [cid for cid, why in problems if why == "GAP 줄 없음"]
    if nogap:
        print("# GAP 줄이 없는 류 %d개(실행이 끝나지 않았거나 범위 밖): 번호 %s" % (len(nogap), ", ".join(str(x) for x in nogap)))
    for p in problems:
        if p[1] != "GAP 줄 없음":
            print("# 짝짓기 문제 류 %d: %s" % p)
    print("# 모순 %d개" % len(contra))
    for cid, bad in contra:
        print("#   류 %d: %s" % (cid, "; ".join(bad)))
    print("# 증명서가 GAP의 c보다 약한 류(증명서 없음 또는 색이 더 많음) %d개" % len(weak))
    for cid, y, k, nh, dt, pc, gd, gc in weak:
        print("#   류 %d |Y|=%d k=%d |N/Y|=%d D_T=%d: 증명서 %s, GAP의 D = %s, c = %d" % (cid, y, k, nh, dt, "없음" if pc is None else "%d색" % pc, gd, gc))
    print("# GAP의 |N/H|가 T 안의 |N/Y|보다 큰 류 %d개" % len(nh_bigger))
    for cid, y, a, b in nh_bigger:
        print("#   류 %d |Y|=%d: |N/Y| = %d, GAP의 |N/H| = %d" % (cid, y, a, b))
    print("# (D_T, GAP의 D, 증명서의 색 수, GAP의 c)별 류 수")
    for key, v in sorted(stats.items(), key=lambda kv: str(kv[0])):
        dt, gd, pc, gc = key
        print("#   D_T=%d, GAP의 D=%s, 증명서 %s, GAP의 c=%s: %d" % (dt, gd, "없음" if pc is None else "%d색" % pc, "미정" if gc is None else gc, v))


if __name__ == "__main__":
    main()
