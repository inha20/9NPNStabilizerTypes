# scripts/compare_linear_recount.py (Claude가 쓴 코드이고 저자 검토 전이다)
# scripts/check_linear_recount.g의 출력(줄 "REC ...")을 첫 계산 notes/check_linear_closed_output.txt의 줄 "LIN ..."과 닫힌 류마다 맞대어 본다.
# 맞대는 값: |H|, 궤도 수, 궤도 크기의 목록, |N/H|, D, c. 번호(류=i/n 또는 번호=i/n)가 같은 줄끼리 맞대고(번호순 비교),
# b = 2, 3, 4에서는 번호를 무시하고 줄 전체를 다중집합으로도 맞댄다. 값이 정해지지 않은("미정") 줄, 닫히지 않은 줄, 핵이 H가 아닌 줄의 수도 센다.
# 쓰는 법(저장소 맨 위 폴더):
#   python3 -I scripts/compare_linear_recount.py notes/check_linear_closed_output.txt <REC 줄이 든 출력 파일> <b>
import re
import sys
import collections

first_path, rec_path, b = sys.argv[1], sys.argv[2], int(sys.argv[3])


def sizes_of(text):
    return tuple(int(x) for x in text.replace(' ', '').split(',') if x)


def parse_first():
    out = {}
    pat = (r'LIN b=(\d+) 류=(\d+)/(\d+) \|H\|=(\d+) H궤도수=(\d+) 궤도크기=\[ ([^\]]*) \] '
           r'\|N/H\|=(\d+) D_lin=(\d+) c_lin=(\d+)')
    for line in open(first_path, encoding='utf-8'):
        m = re.match(pat, line)
        if m and int(m.group(1)) == b:
            out[int(m.group(2))] = (int(m.group(4)), int(m.group(5)), sizes_of(m.group(6)),
                                    int(m.group(7)), int(m.group(8)), int(m.group(9)))
    return out


def parse_rec():
    out = {}
    extra = {}
    pat = (r'REC b=(\d+) (?:류|번호)=(\d+)/(\d+) \|H\|=(\d+) k=(\d+) 궤도크기=\[ ([^\]]*) \] '
           r'\|N/H\|=(\d+) D=(\S+) c=(\S+) 닫힘=(\w+) 핵=(\w+)')
    for line in open(rec_path, encoding='utf-8'):
        m = re.match(pat, line)
        if m and int(m.group(1)) == b:
            d, c = m.group(8), m.group(9)
            idx = int(m.group(2))
            out[idx] = (int(m.group(4)), int(m.group(5)), sizes_of(m.group(6)), int(m.group(7)),
                        int(d) if d.isdigit() else d, int(c) if c.isdigit() else c)
            extra[idx] = (m.group(10), m.group(11))
    return out, extra


first = parse_first()
rec, extra = parse_rec()
print('CMP b=%d: 첫 계산의 닫힌 류 줄 %d개, 재계산의 줄 %d개' % (b, len(first), len(rec)))
only_rec = sorted(set(rec) - set(first))
only_first = sorted(set(first) - set(rec))
diff = [i for i in sorted(set(first) & set(rec)) if first[i] != rec[i]]
print('CMP b=%d: 번호순 비교: 재계산에만 있는 번호 %s, 첫 계산에만 있는 번호 %s, 값이 다른 줄 %d개 %s'
      % (b, only_rec, only_first, len(diff), diff))
if b <= 4:
    same = collections.Counter(first.values()) == collections.Counter(rec.values())
    print('CMP b=%d: 번호를 무시한 다중집합 비교: %s' % (b, '같다' if same else '다르다'))
unresolved = [i for i in sorted(rec) if not isinstance(rec[i][4], int) or not isinstance(rec[i][5], int)]
not_closed = [i for i in sorted(extra) if extra[i][0] != 'true']
bad_kernel = [i for i in sorted(extra) if extra[i][1] != 'true']
print('CMP b=%d: 값이 정해지지 않은 줄 %d개 %s, 닫히지 않은 줄 %d개 %s, 핵이 H가 아닌 줄 %d개 %s'
      % (b, len(unresolved), unresolved, len(not_closed), not_closed, len(bad_kernel), bad_kernel))
dist = collections.Counter((v[4], v[5]) for v in rec.values())
print('CMP b=%d: (D,c)의 분포(재계산): %s' % (b, ', '.join('(%s,%s)x%d' % (k[0], k[1], v) for k, v in sorted(dist.items(), key=lambda t: (str(t[0][0]), str(t[0][1]))))))
