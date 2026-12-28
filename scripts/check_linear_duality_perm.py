# scripts/check_linear_duality_perm.py (Claude가 쓴 코드이고 저자 검토 전이다)
# 노트 3절 (23)의 (16): scripts/check_linear_duality_perm.g의 DP 줄(N/H의 치환군 A(H)와 쌍대 군의 A(tau(H))가 치환 동형인가)을
#   쌍대 대응(scripts/check_linear_duality_clin.g의 DC 줄)과 D_lin, c_lin(notes/check_linear_closed_output.txt의 LIN 줄)에 맞춰 읽는다.
#   치환 동형이 아닌 류에서도 쌍대와 D_lin, c_lin, |N/H|가 같은지를 가린다.
# 입력 셋: (1) DP 출력(b = 2..5를 이어 붙인 파일), (2) DC 출력(notes/check_linear_duality_clin_output.txt), (3) LIN 출력(notes/check_linear_closed_output.txt).
# 세 입력의 류 번호가 같은 류를 가리키는지는 (|H|, 궤도 수, |N/H|)가 같은지로 확인한다. 다르면 오류로 멈춘다.
# 쓰는 법(저장소 맨 위 폴더): python3 -I scripts/check_linear_duality_perm.py notes/check_linear_duality_perm_output.txt notes/check_linear_duality_clin_output.txt notes/check_linear_closed_output.txt
# 출력: DPP 줄. b마다 닫힌 류 수, 치환 동형이 아닌 류 수, 그 류의 (D_lin, c_lin) 분포와 쌍대와의 비교.
import re
import sys
from collections import Counter, defaultdict


def main():
    if len(sys.argv) != 4:
        print("쓰는 법: check_linear_duality_perm.py <DP 출력> <DC 출력> <LIN 출력>")
        sys.exit(2)
    dp = defaultdict(dict)
    for line in open(sys.argv[1], encoding="utf-8"):
        m = re.match(r"DP b=(\d+) 류=(\d+) \|H\|=(\d+) k=(\d+) \|N/H\|=(\d+) A의 위수=(\d+) A의 궤도 길이=\[([^\]]*)\] 쌍대의 A의 궤도 길이=\[([^\]]*)\] 순환 유형 분포 같음=(\S+) 2-부분집합 궤도 길이 모음 같음=(\S+) A\(H\)와 A\(쌍대\)가 치환 동형=(\S+)", line)
        if m:
            b, i = int(m.group(1)), int(m.group(2))
            dp[b][i] = dict(order=int(m.group(3)), k=int(m.group(4)), nh=int(m.group(5)), aord=int(m.group(6)),
                            o1=m.group(7).replace(" ", ""), o2=m.group(8).replace(" ", ""), ct=m.group(9), p2=m.group(10), res=m.group(11))
    dc = defaultdict(dict)
    for line in open(sys.argv[2], encoding="utf-8"):
        m = re.match(r"DC b=(\d+) 류=(\d+) \|H\|=(\d+) 궤도수=(\d+) 궤도크기=\[([^\]]*)\] 쌍대=(\S+)", line)
        if m:
            dc[int(m.group(1))][int(m.group(2))] = m.group(6)
    lin = defaultdict(dict)
    for line in open(sys.argv[3], encoding="utf-8"):
        m = re.match(r"LIN b=(\d+) 류=(\d+)/(\d+) \|H\|=(\d+) H궤도수=(\d+) 궤도크기=\[([^\]]*)\] \|N/H\|=(\d+) D_lin=(\S+) c_lin=(\S+) 판정=(\S+)", line)
        if m:
            lin[int(m.group(1))][int(m.group(2))] = dict(order=int(m.group(4)), k=int(m.group(5)), nh=int(m.group(7)),
                                                         D=m.group(8), c=m.group(9))
    for b in sorted(dp):
        ids = sorted(dp[b])
        for i in ids:
            if i not in lin[b] or i not in dc[b]:
                print("DPP 오류 b=%d 류=%d: LIN 줄이나 DC 줄이 없다" % (b, i))
                sys.exit(1)
            x, y = dp[b][i], lin[b][i]
            if (x["order"], x["k"], x["nh"]) != (y["order"], y["k"], y["nh"]) or x["aord"] != x["nh"]:
                print("DPP 오류 b=%d 류=%d: (|H|, 궤도 수, |N/H|)가 입력들 사이에서 다르거나 A의 위수가 |N/H|와 다르다" % (b, i))
                sys.exit(1)
        bad = [i for i in ids if dp[b][i]["res"] == "거짓"]
        weird = [i for i in ids if dp[b][i]["res"] not in ("참", "거짓")]
        byorb = [i for i in bad if dp[b][i]["o1"] != dp[b][i]["o2"]]
        byp2 = [i for i in bad if dp[b][i]["o1"] != dp[b][i]["o2"] or dp[b][i]["p2"] != "true"]
        ctd = [i for i in ids if dp[b][i]["ct"] != "true"]
        print("DPP b=%d: 닫힌 류 %d개 가운데 N/H의 치환군이 쌍대와 치환 동형이 아닌 류 %d개(그 가운데 N/H의 궤도 길이 모음이 달라서 곧바로 알 수 있는 것 %d개, 2-부분집합 위의 궤도 길이 모음까지 보면 %d개), 위수가 다르거나 그 밖의 결과인 류 %d개"
              % (b, len(ids), len(bad), len(byorb), len(byp2), len(weird)))
        print("DPP b=%d: 원소들의 순환 유형 분포(A(H)의 k개 점 위)가 쌍대와 다른 류 %d개(치환 지표가 같다는 손 증명이 맞으면 0개이다)" % (b, len(ctd)))
        if not bad:
            continue
        pairs = set()
        for i in bad:
            d = dc[b][i]
            if d in ("열림", "목록에 없음") or int(d) == i or int(d) not in bad:
                print("DPP 오류 b=%d 류=%d: 치환 동형이 아닌 류의 쌍대가 자기 자신이거나 치환 동형이 아닌 류 목록에 없다" % (b, i))
                sys.exit(1)
            pairs.add(tuple(sorted((i, int(d)))))
        dd = [i for i in bad if lin[b][i]["D"] != lin[b][int(dc[b][i])]["D"]]
        cd = [i for i in bad if lin[b][i]["c"] != lin[b][int(dc[b][i])]["c"]]
        nd = [i for i in bad if lin[b][i]["nh"] != lin[b][int(dc[b][i])]["nh"]]
        print("DPP b=%d: 치환 동형이 아닌 류는 모두 자기쌍대가 아니고 쌍으로 나온다(쌍 %d개); 이 %d류에서 쌍대와 D_lin이 다른 류 %d개, c_lin이 다른 류 %d개, |N/H|가 다른 류 %d개"
              % (b, len(pairs), len(bad), len(dd), len(cd), len(nd)))
        cnt = Counter((lin[b][i]["D"], lin[b][i]["c"]) for i in bad)
        print("DPP b=%d: 치환 동형이 아닌 류의 (D_lin, c_lin) 분포 %s" % (b, sorted(cnt.items())))
        n_d2 = len([i for i in bad if lin[b][i]["D"] not in ("1",)])
        n_c3 = len([i for i in bad if lin[b][i]["c"] not in ("1", "2")])
        n_cd = len([i for i in bad if lin[b][i]["D"] != lin[b][i]["c"]])
        print("DPP b=%d: 치환 동형이 아닌 류 가운데 D_lin >= 2인 류 %d개, c_lin >= 3(안 나타남)인 류 %d개, c_lin이 D_lin보다 큰 류 %d개"
              % (b, n_d2, n_c3, n_cd))
        print("DPP b=%d: 치환 동형이 아닌 류의 번호 %s" % (b, bad))


main()
