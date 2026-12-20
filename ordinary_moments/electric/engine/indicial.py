"""Monic angular and vector harmonics."""
from geom import *

@lru_cache(None)
def Ylm(l, m):
    assert m >= 0 and l >= m
    n = l - m
    a = [f.fmpq(0)] * (n + 3)
    a[n] = f.fmpq(1)
    for j in range(n - 2, -1, -2):
        a[j] = -a[j + 2] * (j + 1) * (j + 2) / ((n - j) * (n + j + 2 * m + 1))
    return sum((c**j * x for j, x in enumerate(a) if x), zero)

def shape(k, l, m):
    Y = Ylm(l, m)
    P = [m * Y / s, s * Y.dy() - m * c * Y]
    g, A = empty()
    if k in (0, 1, 2):
        i, j = ((0, 0), (0, 1), (1, 1))[k]
        g[i][j] = g[j][i] = Y
    elif k == 3:
        g[2][2] = Y / s
        g[3][3] = -Y * s
    elif k in (4, 5):
        for i in (0, 1):
            g[2 + i][k - 4] = g[k - 4][2 + i] = P[i]
    elif k in (6, 7):
        A[k - 6] = Y
    else:
        A[2:4] = P
    return g, A
