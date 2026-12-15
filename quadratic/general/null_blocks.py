"""2×2 null-plane formula for the bilinear Ricci contraction."""
from gravity import *
p = 1 / (r - u * y)
q = 1 / (r + u * y)
ell = u * t * p * (p + q) / 4
k = u * t * p * (p - q) / 4
al = (r * y - u) * p * p / t


def mul2(g, h):
    return [[sum((g[i][k] * h[k][j] for k in range(2))).norm() for j in range(2)] for i in range(2)]


def components(j):
    h = frame_h(j, 1)
    a, b, c = (h[0][0], h[0][3], h[3][3])

    def d1(f):
        return -(f.dr() + A0[j] * f)

    def d2(f):
        return p * (-t * dy(f, j) + ms[j] * f / t)
    alpha = 4 * k + al
    mix = [[a, b], [-b / 2, -c / 2]]
    C0 = [[q * b / 2 - ell * c - d1(b) / 2, q * c - d1(c) / 2], [(q - p) * a / 2 + alpha * b / 4 + d2(b) / 4, (q - p) * b + al * c / 2 + d2(c) / 4]]
    N0 = [[(p - q / 2) * b + ell * c + d1(b) / 2, (p + q) * a + alpha * b / 2 + d2(b) / 2], [(q - p) * c / 2 - d1(c) / 4, -q * b - al * c / 2 - d2(c) / 4]]
    ch = leg(j, 1)[4]
    for mat2, inds in ((C0, (0, 3)), (N0, (1, 2))):
        for v0, k0 in enumerate(inds):
            for w0, l0 in enumerate(inds):
                assert not mat2[v0][w0] - ch[k0][3][l0], (v0, w0, k0, l0)
    return (mix, C0, N0)


def reduced():
    m1, c1, n1 = components(0)
    m2, c2, n2 = components(1)
    v = mul2(m1, c2)
    w = mul2(m2, c1)
    Z0 = [[(-v[i][j] - w[i][j]).norm() for j in range(2)] for i in range(2)]
    z = derivative(1, Z0[0][1]) + (p - 3 * q) * Z0[0][1]
    z += derivative(2, Z0[1][1]) + (4 * k + 3 * al) * Z0[1][1]
    z += 4 * q * Z0[1][0]
    z -= 2 * sum((c1[i][j] * c2[j][i] + n1[i][j] * n2[j][i] for i, j in product(range(2), repeat=2)))
    return z.norm()
