# scripts/check_subspace_incidence_rank.py (Claude가 쓴 코드이고 저자 검토 전이다; numpy가 필요하다)
# 노트 3절 (23)의 (16): F_2^b의 j차원 부분공간과 k차원 부분공간의 결합행렬(행 = j차원, 열 = k차원, P가 Q에 들면 1)의 계수가
#   1 <= j < k <= b - j에서 j차원 부분공간의 수(행의 수)와 같은지 센다. 이것은 Kantor(Math. Z. 124 (1972) 315-318)의 정리의 b <= 6 경우의 점검이고,
#   노트의 명제 CD (iii)이 이 정리에 기댄다. 계수는 소수 p = 2^31 - 1 위에서 정수 가우스 소거로 센다(p 위의 계수가 행의 수와 같으면 유리수 위의 계수도 같다).
# 쓰는 법(저장소 맨 위 폴더): python3 -I scripts/check_subspace_incidence_rank.py 3 4 5 6   (인자는 b들; b = 6은 1분 안쪽)
# 출력 줄: "RANK b=.. j=.. k=.. 행(j차원)=.. 열(k차원)=.. p 위의 계수=.. 행의 수와 같음=예/아니오"
import sys
import numpy as np

P = 2 ** 31 - 1


def subspaces(b, d):
    # F_2^b의 d차원 부분공간을 0이 아닌 벡터(비트마스크)의 집합으로 모두 만든다.
    seen = set()
    out = []

    def rec(count, span, start):
        if count == d:
            key = frozenset(span - {0})
            if key not in seen:
                seen.add(key)
                out.append(key)
            return
        for v in range(start, 2 ** b):
            if v in span:
                continue
            rec(count + 1, span | {x ^ v for x in span}, v + 1)

    rec(0, {0}, 1)
    return out


def rank_mod_p(a):
    a = a.astype(np.int64) % P
    rows, cols = a.shape
    r = 0
    for c in range(cols):
        if r == rows:
            break
        piv = None
        for i in range(r, rows):
            if a[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        a[[r, piv]] = a[[piv, r]]
        inv = pow(int(a[r, c]), P - 2, P)
        a[r] = (a[r] * inv) % P
        nz = np.nonzero(a[:, c])[0]
        for i in nz:
            if i != r:
                a[i] = (a[i] - a[i, c] * a[r]) % P
        r += 1
    return r


def main():
    for b in [int(x) for x in sys.argv[1:]]:
        S = {d: subspaces(b, d) for d in range(1, b)}
        for j in range(1, b):
            for k in range(j + 1, b - j + 1):
                A = np.zeros((len(S[j]), len(S[k])), dtype=np.int64)
                for r, Pj in enumerate(S[j]):
                    for c, Qk in enumerate(S[k]):
                        if Pj <= Qk:
                            A[r, c] = 1
                rk = rank_mod_p(A)
                print("RANK b=%d j=%d k=%d 행(j차원)=%d 열(k차원)=%d p 위의 계수=%d 행의 수와 같음=%s"
                      % (b, j, k, len(S[j]), len(S[k]), rk, "예" if rk == len(S[j]) else "아니오"), flush=True)


main()
