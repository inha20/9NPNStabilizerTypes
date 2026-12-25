/* scripts/affstab.c
   F_2^m 의 점 색칠 chi 에 대해 chi(g(x)) = chi(x) (모든 x) 인 아핀 변환 g(x) = Mx + t, M in GL(m,2) 의 개수를 정의 그대로 센다.
   (GAP 의 집합 안정자와 독립인 점검이고, m = 8 처럼 GAP 의 되돌이 탐색이 느린 경우에 쓴다.) Claude가 쓴 코드이고 저자 검토 전이다.
   방법: g 는 y0 = g(0), y_i = g(e_i) 로 정해진다. y0, y1, ... 을 차례로 정하고, 매번 새로 생기는 span 의 점(2^(j-1) 개)의 색이 맞는지 본다.
         y_j 가 앞의 아핀 span 안에 있으면 d_j 가 일차종속이므로 버린다. 잎에 닿으면 하나를 센다. 개수가 cap 을 넘으면 멈추고 -1 을 쓴다.
   입력(표준입력): m, 색칠의 수 Z, cap, 다음에 색칠 Z 개(각각 2^m 개의 정수; chi[x], x = 0..2^m-1, 점 번호 x+1 의 색)
   출력: 색칠마다 한 줄에 개수(또는 -1).
   컴파일: gcc -O2 -o affstab scripts/affstab.c */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int m, n;
static int *chi;
static int y0, ycur[16];
static int *img;       /* img[x], x < 2^j */
static char *used;     /* used[v] : v 가 현재 span 의 상 */
static long long cnt, cap;
static int aborted;

static void rec(int j) {
    /* j-1 개의 방향이 정해졌고(span 은 2^(j-1) 점), 이제 e_j 의 상을 정한다 (j = 1..m) */
    if (aborted) return;
    if (j > m) {
        cnt++;
        if (cap >= 0 && cnt > cap) aborted = 1;
        return;
    }
    int bit = 1 << (j - 1);
    int need = chi[bit];
    for (int v = 0; v < n; v++) {
        if (chi[v] != need) continue;
        if (used[v]) continue;
        /* 새 점들 x = bit | low (low < bit) 의 상 = img[low] ^ y0 ^ v ... : img[bit] = v, img[bit|low] = img[low] ^ (v ^ y0) */
        int d = v ^ y0;
        int ok = 1;
        for (int low = 0; low < bit; low++) {
            int w = img[low] ^ d;
            if (chi[w] != chi[bit | low]) { ok = 0; break; }
        }
        if (!ok) continue;
        /* 일차독립: d 가 앞 방향들의 span 에 없으면 img[low]^d 는 모두 새 점이다. used[v] 가 false 인 것만으로 충분하다(v = img[bit] 가 span 안이면 used). */
        for (int low = 0; low < bit; low++) {
            int w = img[low] ^ d;
            img[bit | low] = w;
            used[w] = 1;
        }
        rec(j + 1);
        for (int low = 0; low < bit; low++) used[img[bit | low]] = 0;
        if (aborted) return;
    }
}

int main(void) {
    int Z;
    if (scanf("%d %d %lld", &m, &Z, &cap) != 3) return 1;
    n = 1 << m;
    chi = malloc(sizeof(int) * n);
    img = malloc(sizeof(int) * n);
    used = malloc(n);
    for (int z = 0; z < Z; z++) {
        for (int x = 0; x < n; x++) if (scanf("%d", &chi[x]) != 1) return 2;
        cnt = 0; aborted = 0;
        for (int a = 0; a < n; a++) {
            if (chi[a] != chi[0]) continue;
            y0 = a;
            memset(used, 0, n);
            img[0] = a; used[a] = 1;
            rec(1);
            if (aborted) break;
        }
        if (aborted) printf("-1\n"); else printf("%lld\n", cnt);
        fflush(stdout);
    }
    return 0;
}
