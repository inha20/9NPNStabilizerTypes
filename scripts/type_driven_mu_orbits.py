#!/usr/bin/env python3
r"""
type_driven_mu_orbits.py
========================
열의 중복도 함수 mu : F_2^m \ {0} -> N (합이 n, 지지가 F_2^m 을 생성)의 GL(m,2)-궤도 대표를 n = 2..nmax 에서 나열해
GAP 파일로 쓴다. `scripts/type_driven_absent.g` 의 RunM 이 이 파일(MUREPS)을 읽어 mu 마다 A_mu 가 속한 류를 정한다.
(노트 `2026-11-12_stabilizer_types.md` 3절 "일반 n (5)": 변수를 모두 쓰는 닫힌 군의 류는 mu 의 GL-궤도와 K 의 Gamma_mu-류의 쌍과 일대일로 대응한다.)

mu 는 GL(m,2) 의 작용 (mu o B)(v) = mu(B v) 로 궤도를 이룬다. 벡터 v 는 정수 v 의 비트로 쓴다(1 <= v <= 2^m - 1).
GL(m,2) 는 기본행렬 E_{01} 하나와 좌표 순환 하나로 생성한다(E_{01} 을 순환 이동으로 켤레하면 모든 E_{i,i+1} 이 되고 그 교환자로
모든 기본행렬이 나오며, 기본행렬은 GL(m,2) 를 생성한다. m = 1 은 자명군).

사용: python3 -I scripts/type_driven_mu_orbits.py m nmax 출력.g
출력: MUREPS := [ [n, 궤도 크기, [mu(1), .., mu(2^m - 1)]], ... ];   GLORDER := |GL(m,2)|;
점검: 궤도 크기의 합 = 지지가 F_2^m 을 생성하는 mu 의 총수(n 마다; 어긋나면 AssertionError. 궤도가 서로소로 모든 mu 를 덮는다는 내부 점검일 뿐
      생성원이 GL(m,2) 전체를 만드는지는 말하지 못한다). 생성원이 GL(m,2) 를 다 만드는지는 type_driven_absent.g 의 RunM 이 mu 마다
      |Stab_GL(mu)| x (궤도 크기) = |GL(m,2)| 를 GAP 에서 따로 확인해 점검한다. n <= 9 로 자르면 mu 의 류의 수가 m = 2, 3, 4 에서
      43, 131, 240개로 scripts/check_translation_type_groups.py 가 낸 값과 같다.

2026-11-27. Claude가 쓴 코드이고 저자 검토 전이다. 2026-11-27 의 임시 스크립트(gen_mu_reps.py)를 정리한 것이다.
"""
import sys


def main():
    m = int(sys.argv[1])
    nmax = int(sys.argv[2])
    out = sys.argv[3]
    d = (1 << m) - 1

    def trans(i, j):
        # 기본행렬: v -> v xor (bit_j(v) 를 bit_i 에 더함)
        return [(v ^ (((v >> j) & 1) << i)) for v in range(1, d + 1)]

    def cyc():
        return [(((v << 1) | (v >> (m - 1))) & d) for v in range(1, d + 1)]

    gens = []
    if m >= 2:
        gens.append(trans(0, 1))
    gens.append(cyc())

    def act(mu, g):
        # (mu o B)(v) = mu(B v); g[v-1] = B v
        return tuple(mu[g[v] - 1] for v in range(d))

    def spans(mu):
        basis = []
        for v in range(1, d + 1):
            if mu[v - 1] > 0:
                x = v
                for b in basis:
                    x = min(x, x ^ b)
                if x:
                    basis.append(x)
        return len(basis) == m

    def compositions(n, parts):
        if parts == 1:
            yield (n,)
            return
        for a in range(n + 1):
            for rest in compositions(n - a, parts - 1):
                yield (a,) + rest

    def gl_order(mm):
        o = 1
        for i in range(mm):
            o *= (1 << mm) - (1 << i)
        return o

    reps = []
    for n in range(2, nmax + 1):
        seen = set()
        cnt = 0
        nspan = 0
        for mu in compositions(n, d):
            if not spans(mu):
                continue
            nspan += 1
            if mu in seen:
                continue
            orb = {mu}
            stack = [mu]
            while stack:
                x = stack.pop()
                for g in gens:
                    y = act(x, g)
                    if y not in orb:
                        orb.add(y)
                        stack.append(y)
            seen |= orb
            reps.append((n, len(orb), min(orb)))
            cnt += 1
        s = sum(r[1] for r in reps if r[0] == n)
        assert s == nspan, (n, s, nspan)
        print("m=%d n=%d: 궤도 %d개, 지지가 생성하는 mu %d개" % (m, n, cnt, nspan), file=sys.stderr)

    with open(out, "w") as f:
        f.write("MUREPS := [\n")
        f.write(",\n".join("[%d,%d,[%s]]" % (n, o, ",".join(map(str, mu))) for (n, o, mu) in reps))
        f.write("\n];\n")
        f.write("GLORDER := %d;\n" % gl_order(m))


if __name__ == "__main__":
    main()
