# scripts/check_linear_duality_clin.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16): 쌍대(역전치) 대응이 점에서 닫힌 류의 (D_lin, c_lin)를 지키는지 견준다.
# 입력 둘: (1) scripts/check_linear_duality_clin.g의 출력(DC 줄; b = 2..5를 이어 붙인 파일), (2) notes/check_linear_closed_output.txt(LIN 줄).
# 두 입력의 류 번호가 같은 류를 가리키는지는 (|H|, 궤도 길이들)이 같은지로 확인한다. 다르면 오류로 멈춘다.
# 쓰는 법(저장소 맨 위 폴더): python3 -I scripts/check_linear_duality_clin.py notes/check_linear_duality_clin_output.txt notes/check_linear_closed_output.txt
# 출력: DCC 줄. b마다 닫힌 류 수, 쌍대도 닫힌 류 수, 자기쌍대 수, D_lin, c_lin, |N/H|가 쌍대끼리 같은지, 안 나타나는(c_lin >= 3) 류가 쌍대에서 닫혀 있는지, 같지 않은 쌍의 목록.
import re
import sys
from collections import Counter, defaultdict


def lst(s):
    s = s.strip()
    return [int(x) for x in s.split(",") if x.strip()] if s else []


def main():
    if len(sys.argv) != 3:
        print("쓰는 법: check_linear_duality_clin.py <DC 출력> <LIN 출력>")
        sys.exit(2)
    dc = defaultdict(dict)
    for line in open(sys.argv[1], encoding="utf-8"):
        m = re.match(r"DC b=(\d+) 류=(\d+) \|H\|=(\d+) 궤도수=(\d+) 궤도크기=\[([^\]]*)\] 쌍대=(\S+)", line)
        if m:
            b, i = int(m.group(1)), int(m.group(2))
            dc[b][i] = dict(order=int(m.group(3)), k=int(m.group(4)), orbs=lst(m.group(5)), dual=m.group(6))
    lin = defaultdict(dict)
    for line in open(sys.argv[2], encoding="utf-8"):
        m = re.match(r"LIN b=(\d+) 류=(\d+)/(\d+) \|H\|=(\d+) H궤도수=(\d+) 궤도크기=\[([^\]]*)\] \|N/H\|=(\d+) D_lin=(\S+) c_lin=(\S+) 판정=(\S+)", line)
        if m:
            b, i = int(m.group(1)), int(m.group(2))
            lin[b][i] = dict(order=int(m.group(4)), k=int(m.group(5)), orbs=lst(m.group(6)), nh=int(m.group(7)),
                             D=m.group(8), c=m.group(9), verdict=m.group(10))
    for b in sorted(dc):
        ids = sorted(dc[b])
        miss = [i for i in ids if i not in lin[b]]
        if miss:
            print("DCC 오류 b=%d: LIN 줄이 없는 번호 %s" % (b, miss[:10]))
            sys.exit(1)
        for i in ids:
            if dc[b][i]["order"] != lin[b][i]["order"] or dc[b][i]["orbs"] != lin[b][i]["orbs"]:
                print("DCC 오류 b=%d 류=%d: 두 입력의 (|H|, 궤도 길이)가 다르다" % (b, i))
                sys.exit(1)
        # G 자신은 쌍대가 자기 자신이고 D = c = 1이다. 목록에 G가 드는지는 위수(GL(b,2)의 위수)로 가린다(b = 2, 3, 4는 들고 b = 5는 안 든다).
        glord = 1
        for t in range(b):
            glord *= 2 ** b - 2 ** t
        has_g = any(dc[b][i]["order"] == glord for i in ids)
        pairs = []
        nopen = 0
        for i in ids:
            d = dc[b][i]["dual"]
            if d == "열림":
                nopen += 1
                continue
            j = int(d)
            if j not in dc[b]:
                print("DCC 오류 b=%d 류=%d: 쌍대 번호 %s가 닫힌 류 목록에 없다" % (b, i, d))
                sys.exit(1)
            if dc[b][j]["dual"] != str(i):
                print("DCC 오류 b=%d 류=%d: 쌍대의 쌍대가 제자리가 아니다" % (b, i))
                sys.exit(1)
            pairs.append((i, j))
        selfd = [i for i, j in pairs if i == j]
        print("DCC b=%d: 점에서 닫힌 류 %d개(G 자신 %s), 쌍대도 점에서 닫힘 %d개, 자기쌍대 %d개, 쌍대가 점에서 안 닫힘 %d개"
              % (b, len(ids), "포함" if has_g else "제외", len(pairs), len(selfd), nopen))
        diff = {"D": [], "c": [], "nh": [], "k": [], "verdict": []}
        for i, j in pairs:
            if i > j:
                continue
            for key, f in (("D", "D"), ("c", "c"), ("nh", "nh"), ("k", "k"), ("verdict", "verdict")):
                if lin[b][i][f] != lin[b][j][f]:
                    diff[key].append((i, j))
        npairs = len([1 for i, j in pairs if i <= j])
        print("DCC b=%d: 쌍(자기쌍대 포함) %d개 중 D_lin이 다른 쌍 %d개, c_lin이 다른 쌍 %d개, |N/H|가 다른 쌍 %d개, 궤도 수가 다른 쌍 %d개, 판정(나타남/안나타남)이 다른 쌍 %d개"
              % (b, npairs, len(diff["D"]), len(diff["c"]), len(diff["nh"]), len(diff["k"]), len(diff["verdict"])))
        for key in ("D", "c", "verdict"):
            for i, j in diff[key][:25]:
                print("DCC b=%d %s가 다른 쌍 (%d, %d): (D, c, |N/H|, k) = (%s, %s, %d, %d)와 (%s, %s, %d, %d)"
                      % (b, "D_lin" if key == "D" else ("c_lin" if key == "c" else "판정"), i, j,
                         lin[b][i]["D"], lin[b][i]["c"], lin[b][i]["nh"], lin[b][i]["k"],
                         lin[b][j]["D"], lin[b][j]["c"], lin[b][j]["nh"], lin[b][j]["k"]))
        # 점 궤도 크기의 모음이 쌍대와 다른 쌍(궤도 수는 같다; 크기까지 같지는 않으므로 일치는 자명하지 않다)
        osz = [(i, j) for i, j in pairs if i < j and sorted(dc[b][i]["orbs"]) != sorted(dc[b][j]["orbs"])]
        ex = ""
        if osz:
            i, j = osz[0]
            ex = ", 예: 류 %d의 점 궤도 크기 %s와 류 %d의 %s" % (i, dc[b][i]["orbs"], j, dc[b][j]["orbs"])
        print("DCC b=%d: 쌍(자기쌍대 제외) %d개 중 점 궤도 크기의 모음이 다른 쌍 %d개%s"
              % (b, len([1 for i, j in pairs if i < j]), len(osz), ex))
        cnt = Counter((lin[b][i]["D"], lin[b][i]["c"]) for i in ids)
        print("DCC b=%d: (D_lin, c_lin)의 분포 %s" % (b, sorted(cnt.items())))
        absent = [i for i in ids if lin[b][i]["c"] not in ("1", "2")]
        closed_abs = [i for i in absent if dc[b][i]["dual"] != "열림" and lin[b][int(dc[b][i]["dual"])]["c"] not in ("1", "2")]
        print("DCC b=%d: 안 나타나는(c_lin >= 3) 류 %d개 가운데 쌍대도 안 나타나는 류 %d개" % (b, len(absent), len(closed_abs)))
        npres = [i for i in ids if lin[b][i]["c"] in ("1", "2")]
        print("DCC b=%d: 나타나는 류 %d개 가운데 쌍대도 나타나는 류 %d개" % (
            b, len(npres), len([i for i in npres if dc[b][i]["dual"] != "열림" and lin[b][int(dc[b][i]["dual"])]["c"] in ("1", "2")])))


main()
