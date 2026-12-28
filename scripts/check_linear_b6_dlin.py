# scripts/check_linear_b6_dlin.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16)의 계산 5(요약): scripts/check_linear_b6_dlin.g가 낸 "D6 류=..." 줄(류마다 D_lin(H)와 D_lin(쌍대))과
#   scripts/check_linear_b6_duality_c.py가 낸 "C6 류=..." 줄(류마다 c(H)와 c(쌍대))을 류 번호로 맞추어 견준다.
# 견주는 것: (가) D_lin(H)와 D_lin(쌍대)가 같은 류의 수(하한..상한이 같은 값), |N/H|가 같은 류의 수, 점검=ok가 아닌 류의 수.
#   (나) D_lin = 1(곧 N_G(H) = H)인 류에서 c의 분포와 "D_lin = 1이면 c <= 2"를 깨는 류, (다) c <= D_lin + 1을 깨는 류와 D_lin <= c를 깨는 류, (라) D_lin 대 c의 교차표.
#   c는 결정된 류에서만 쓴다(C6 줄에서 두 쪽이 모두 결정된 마지막 줄이 이긴다). c = 0은 MAXC색(궤도 수가 KMAX3보다 크면 2색)까지의 어느 분할도 안정자군이 H가 아니라는 뜻이므로
#   "c >= MAXC+1"(k <= KMAX3) 또는 "c >= 3"(k > KMAX3)로 읽는다. 더 큰 MAXC로 다시 센 줄이 뒤에 있으면 그 줄의 정확한 c가 이긴다.
# 쓰는 법(저장소 맨 위 폴더): python3 -I scripts/check_linear_b6_dlin.py MAXC KMAX3 파일 [파일 ...]
#   파일은 "C6 류=" 줄과 "D6 류=" 줄을 어느 쪽이든 담을 수 있고 앞에서부터 읽는다(같은 류의 결정된 C6 줄은 뒤의 것이 이긴다).
#   (예: python3 -I scripts/check_linear_b6_dlin.py 3 9 notes/check_linear_b6_duality_c_output.txt notes/check_linear_b6_dlin_output.txt)
# 출력: "D6 요약: ..." 줄들.
import sys
import re
from collections import Counter

CPAT = re.compile(r"C6 류=(\d+) \|H\|=(\d+) k=(\d+) 점궤도\(H\)=(\[[^\]]*\]) 점궤도\(쌍대\)=(\[[^\]]*\]) c\(H\)=(\S+) c\(쌍대\)=(\S+) ")
DPAT = re.compile(r"D6 류=(\d+) \|H\|=(\d+) k=(\d+) \|N/H\|=(\d+) D\(H\)=(\d+)\.\.(\d+) \|N쌍대/쌍대\|=(\d+) D\(쌍대\)=(\d+)\.\.(\d+) 점검=(\S+) ")


def read_all(files):
    best = {}
    drec = {}
    for fn in files:
        for line in open(fn, encoding="utf-8"):
            m = CPAT.match(line)
            if m:
                i = int(m.group(1))
                rec = dict(order=int(m.group(2)), k=int(m.group(3)), ch=m.group(6), cd=m.group(7))
                decided = rec["ch"] != "None" and rec["cd"] != "None"
                if i not in best or decided or not (best[i]["ch"] != "None" and best[i]["cd"] != "None"):
                    best[i] = rec
                continue
            m = DPAT.match(line)
            if m:
                i = int(m.group(1))
                drec[i] = dict(order=int(m.group(2)), k=int(m.group(3)), n=int(m.group(4)), d=(int(m.group(5)), int(m.group(6))),
                               nd=int(m.group(7)), dd=(int(m.group(8)), int(m.group(9))), chk=m.group(10))
    return best, drec


def main():
    maxc = int(sys.argv[1])
    kmax3 = int(sys.argv[2])
    best, drec = read_all(sys.argv[3:])
    cdec = {i: r for i, r in best.items() if r["ch"] != "None" and r["cd"] != "None"}
    ids = sorted(drec)
    print("D6 요약: 류 %d개(번호 %d..%d)의 D_lin을 읽었다. 점검=ok가 아닌 류 %d개" % (len(ids), ids[0], ids[-1], sum(1 for i in ids if drec[i]["chk"] != "ok")))
    nd_diff = [i for i in ids if drec[i]["n"] != drec[i]["nd"]]
    dd_diff = [i for i in ids if drec[i]["d"] != drec[i]["dd"]]
    unres = [i for i in ids if drec[i]["d"][0] != drec[i]["d"][1] or drec[i]["dd"][0] != drec[i]["dd"][1]]
    print("D6 요약: |N/H| != |N쌍대/쌍대|인 류 %d개 %s" % (len(nd_diff), nd_diff[:20]))
    print("D6 요약: D_lin(H) != D_lin(쌍대)(하한..상한이 다른 류)인 류 %d개 %s" % (len(dd_diff), dd_diff[:20]))
    print("D6 요약: D_lin이 한 값으로 정해지지 않은(하한 < 상한) 류 %d개 %s" % (len(unres), unres[:20]))

    def dval(r):
        return r["d"][0] if r["d"][0] == r["d"][1] else "%d..%d" % r["d"]

    dist = Counter(dval(drec[i]) for i in ids)
    print("D6 요약: D_lin(H)의 분포 %s" % sorted(dist.items(), key=lambda x: str(x[0])))
    n1 = [i for i in ids if drec[i]["n"] == 1]
    print("D6 요약: N_G(H) = H(곧 D_lin = 1)인 류 %d개; D_lin = 1인 류와 |N/H| = 1인 류가 같은가: %s" % (len(n1), sorted(n1) == sorted(i for i in ids if drec[i]["d"] == (1, 1))))

    def clabel(i):
        r = cdec[i]
        if r["ch"] == "0":
            return ("ge", maxc + 1) if r["k"] <= kmax3 else ("ge", 3)
        return ("eq", int(r["ch"]))

    def ctext(i):
        kind, v = clabel(i)
        return ("c=%d" if kind == "eq" else "c>=%d") % v

    both = [i for i in ids if i in cdec]
    chd = [i for i in both if cdec[i]["ch"] != cdec[i]["cd"]]
    print("D6 요약: c가 결정된 류 %d개(D_lin을 읽은 류 %d개 가운데); c(H) != c(쌍대)인 류 %d개 %s" % (len(both), len(ids), len(chd), chd[:20]))
    print("D6 요약: c가 아직 결정되지 않은 류(C6 줄이 없거나 시간 제한) %d개" % (len(ids) - len(both)))
    cross = Counter((dval(drec[i]), ctext(i)) for i in both)
    print("D6 요약: (D_lin(H), c) 교차표 %s" % sorted(cross.items(), key=lambda x: (str(x[0][0]), x[0][1])))
    d1 = [i for i in both if drec[i]["d"] == (1, 1)]
    print("D6 요약: D_lin = 1이고 c가 결정된 류 %d개의 c 분포 %s" % (len(d1), sorted(Counter(ctext(i) for i in d1).items())))
    d1all = [i for i in ids if drec[i]["d"] == (1, 1)]
    print("D6 요약: D_lin = 1인 류 %d개 가운데 c가 결정되지 않은 류 %d개 %s" % (len(d1all), len([i for i in d1all if i not in cdec]), [i for i in d1all if i not in cdec][:30]))
    bad1 = [i for i in d1 if not (clabel(i)[0] == "eq" and clabel(i)[1] <= 2)]
    print("D6 요약: D_lin = 1인데 c >= 3인 류(\"D_lin = 1이면 c <= 2\"를 깨는 류) %d개 %s" % (len(bad1), [(i, drec[i]["order"], drec[i]["k"], ctext(i)) for i in bad1[:30]]))
    viol = []
    dgtc = []
    for i in both:
        kind, v = clabel(i)
        dlo, dhi = drec[i]["d"]
        if kind == "eq" and dlo > v:
            dgtc.append(i)
        if v > dhi + 1:
            viol.append(i)
    print("D6 요약: c > D_lin + 1이 확실한 류 %d개 %s" % (len(viol), viol[:30]))
    print("D6 요약: D_lin > c인 류(모순; 있으면 계산 오류) %d개 %s" % (len(dgtc), dgtc[:30]))
    ge = [i for i in both if clabel(i)[0] == "ge"]
    print("D6 요약: c의 하한만 아는 류 %d개의 (번호, k, |N/H|, D_lin, c의 하한) %s" % (len(ge), [(i, drec[i]["k"], drec[i]["n"], dval(drec[i]), ctext(i)) for i in ge[:80]]))
    ex = [i for i in both if clabel(i)[0] == "eq" and drec[i]["d"][0] == drec[i]["d"][1]]
    eq = [i for i in ex if clabel(i)[1] == drec[i]["d"][0]]
    gap1 = [i for i in ex if clabel(i)[1] == drec[i]["d"][0] + 1]
    other = [i for i in ex if clabel(i)[1] not in (drec[i]["d"][0], drec[i]["d"][0] + 1)]
    print("D6 요약: c와 D_lin이 모두 정확한 류 %d개 가운데 c = D_lin인 류 %d개, c = D_lin + 1인 류 %d개, 그 밖의 류 %d개 %s" % (len(ex), len(eq), len(gap1), len(other), other[:20]))
    print("D6 요약: c = D_lin + 1인 류의 (D_lin, c) 분포 %s" % sorted(Counter((drec[i]["d"][0], clabel(i)[1]) for i in gap1).items()))


main()
