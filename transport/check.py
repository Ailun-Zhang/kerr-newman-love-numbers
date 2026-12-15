"""End-to-end exact checks of Eqs. (9)-(15) and (18) of TRANSPORT.md.
Python 3.10+ and SymPy (used only for exact Gaussian-rational arithmetic).
No data files. Fixed seeds. No finite differences, simplifiers or external calls.
"""

from functools import lru_cache
from math import factorial
from random import Random

from sympy.polys.domains import QQ_I as Q

ZERO, ONE = Q.zero, Q.one
ORDER = 4  # two angular derivatives in the solution, two more in curvature
IX = range(4)
V, R, Y, W = IX
SIGNS = (-1, 1)


class Jet:
    """Coefficients of (r-r0)^i (y-y0)^j through total order four."""

    def __init__(self, x=0):
        self.c = x if isinstance(x, dict) else {(0, 0): Q.convert(x)}

    @staticmethod
    def asjet(z):
        return z if isinstance(z, Jet) else Jet(z)

    def __getitem__(self, index):
        return self.c.get(index, ZERO)

    def __neg__(self):
        return Jet({k: -a for k, a in self.c.items()})

    def __add__(self, b):
        v = self.c.copy()
        for k, a in self.asjet(b).c.items():
            v[k] = v.get(k, ZERO) + a
        return Jet(v)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-self.asjet(b))

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        v = {}
        right = self.asjet(b).c
        for (i, j), a in self.c.items():
            if not a:
                continue
            for (l, k), t in right.items():
                if t and i + j + k + l <= ORDER:
                    key = i + l, j + k
                    v[key] = v.get(key, ZERO) + a * t
        return Jet(v)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            return self.inv() ** (-n)
        z = Jet(1)
        for _ in range(n):
            z = z * self
        return z

    def inv(self):
        s = ONE / self[0, 0]
        h = 1 - self * s
        z = Jet(1)
        for _ in range(ORDER):
            z = 1 + h * z
        return z * s

    def __truediv__(self, b):
        return self * self.asjet(b).inv()

    def __rtruediv__(self, b):
        return self.inv() * b

    def dy(self):
        return Jet({(i, j - 1): a * j for (i, j), a in self.c.items() if j})


def matrix(fun):
    return [[fun(i, j) for j in IX] for i in IX]


def test_case(name, r0, y0, spin, mode, seed):
    rand = Random(seed)

    def data():
        return Jet({(0, j): Q(rand.randrange(-9, 10), rand.randrange(-9, 10))
                    for j in range(ORDER + 1)})

    r = Jet({(0, 0): r0, (1, 0): ONE})
    y = Jet({(0, 0): y0, (0, 1): ONE})
    u = Jet(Q(0, 1) * spin)
    s, c = 1 - y*y, u*y
    sig = r*r - c*c
    f = 1 - 2*r/sig  # M=1
    n = [Jet(1), Jet(), Jet(), u*s]

    def ang(fun, sign):
        return fun.dy() + mode*sign*fun/s

    # Independent coordinate Kerr metric, in the order v,r,y,w.
    g = [[f, -1, 0, -2*r*u*s/sig],
         [-1, 0, 0, -u*s],
         [0, 0, -sig/s, 0],
         [-2*r*u*s/sig, -u*s, 0, s*(r*r-u*u-2*r*u*u*s/sig)]]
    g = matrix(lambda i, j: Jet.asjet(g[i][j]))
    inv = [[u*u*s, -r*r+u*u, 0, -u],
           [-r*r+u*u, -r*r+2*r+u*u, 0, -u],
           [0, 0, -s, 0],
           [-u, -u, 0, 1/s]]
    gi = matrix(lambda i, j: (Jet.asjet(inv[i][j]) / sig)[0, 0])

    # All gravitational and electromagnetic free integration functions are
    # independent complex Taylor polynomials. Their common Fourier factor is implicit.
    E, G, Z1, Z2 = (data() for _ in range(4))
    eta = ((r*r+c*c)*E+r*G)/sig
    z = (r*Z1+(r*r+c*c)*Z2)/sig + (4*c*c*r*E+(r*r+c*c)*G)/sig**2
    H = matrix(lambda i, j: Jet())
    H[Y][Y], H[W][W] = -sig*eta/s, sig*eta*s
    p = [Jet() for _ in IX]
    for o in SIGNS:
        d = o*c
        L, B = data(), data()
        K = L+B/(r+d)
        left = [Jet(), Jet(), Jet(1), o*s]
        H = matrix(lambda i, j: H[i][j]+sig*K*left[i]*left[j]/4)
        F = ang(G-2*d*E, o) + o*u*s*L + s*ang(B, -o)/2 + s.dy()*B
        P = (r, r**4-6*d*d*r*r-3*d**4, r*r+d*d)
        U = (-1/(2*(r+d)**2),
             (2*d**4-2*d**3*r+4*d*d*r*r+d*r**3+r**4)/((r-d)*(r+d)**2),
             2*d*r/((r-d)*(r+d)**2))
        Vrad = (1/(r+d)**3,
                -4*d*d*(d*d+2*d*r+5*r*r)/((r-d)*(r+d)**3),
                (r-d)/(r+d)**3)
        for A, num, u_i, v_i in zip((data(), data(), -F/2), P, U, Vrad):
            piece = A*num/(r+d)**2
            p[Y] += piece/2
            p[W] += o*s*piece/2
            z -= (u_i*ang(s*A, -o) + o*u*s*v_i*A)/2
    h = matrix(lambda i, j: H[i][j]+p[i]*n[j]+n[i]*p[j]+z*n[i]*n[j])
    by, bw, a1, a2 = (data() for _ in range(4))
    av = (r*a1+(r*r+c*c)*a2-c*(bw.dy()-mode*by))/sig
    pot = [av, Jet(), by, bw+u*s*av]

    # Residual diffeomorphism from (18), converted to a coordinate vector.
    alpha, rho0 = data(), data()
    X = [alpha, rho0, Jet(), Jet()]
    for o in SIGNS:
        d = o*c
        grad = (-s*alpha.dy()+o*mode*alpha)/2
        xs = ((r+d)*data()-grad)/(r-d)
        X[Y] += xs
        X[W] += o*xs/s
    X[V] -= n[W]*X[W]
    X[R] -= n[W]*X[W]

    # Independent coordinate calculations. Never use the null-frame ODEs below.
    def partial(x, k, inds):
        if V in inds:
            return ZERO
        i, j, p = inds.count(R), inds.count(Y), inds.count(W)
        return x[i, j] * factorial(i) * factorial(j) * (k**p)

    @lru_cache(None)
    def dg(order, i, j, *inds):
        return partial((g, h)[order][i][j], order*mode, inds)

    @lru_cache(None)
    def first(order, i, j, k):
        return (dg(order, i, j, k)+dg(order, i, k, j)-dg(order, j, k, i))/2

    dgi = matrix(lambda i, j: -sum(gi[i][b]*dg(1, b, a)*gi[a][j]
                                     for b in IX for a in IX))

    @lru_cache(None)
    def product(order, b, c_, a, d):
        return sum((gi, dgi)[l][i][j]*first(n1, i, b, c_)*first(n2, j, a, d)
                   for l in range(order+1)
                   for n1 in range(order-l+1) for n2 in (order-l-n1,)
                   for i in IX for j in IX)

    @lru_cache(None)
    def riem(order, a, b, c_, d):
        return ((dg(order, a, d, b, c_)+dg(order, b, c_, a, d)
                 -dg(order, a, c_, b, d)-dg(order, b, d, a, c_))/2
                + product(order, b, c_, a, d)-product(order, b, d, a, c_))

    def gamma(i, j, k):
        return sum(gi[i][l]*first(0, l, j, k) for l in IX)

    def field(i, j, *extra):
        return partial(pot[j], mode, (i,)+extra)-partial(pot[i], mode, (j,)+extra)

    def verify(label, value):
        if value != ZERO:
            raise AssertionError((name, label, value))

    for i in IX:
        for j in IX:
            verify(("inverse", i, j), sum(dg(0, i, b)*gi[b][j] for b in IX)-int(i == j))
        verify(("gauge", i), sum(
            X[a][0, 0]*dg(0, R, i, a)
            + dg(0, i, a)*partial(X[a], mode, (R,))
            + dg(0, R, a)*partial(X[a], mode, (i,))
            for a in IX))
        verify(("Ric0", i), sum(gi[a][b]*riem(0, a, R, b, i) for a in IX for b in IX))
        verify(("dRic", i), sum(gi[a][b]*riem(1, a, R, b, i)
                               + dgi[a][b]*riem(0, a, R, b, i)
                               for a in IX for b in IX))
    for i in (Y, W):
        ni = n[i][0, 0]
        verify(("Maxwell projection", i), field(R, i)-ni*field(R, V))
        for j in (Y, W):
            nj = n[j][0, 0]
            verify(("screen", i, j), riem(1, R, i, R, j)
                   -ni*riem(1, R, V, R, j)-nj*riem(1, R, i, R, V)
                   +ni*nj*riem(1, R, V, R, V))
    verify("current", sum(gi[i][j]*(field(j, R, i) - sum(
           gamma(l, i, j)*field(l, R) + gamma(l, i, R)*field(j, l)
           for l in IX)) for i in IX for j in IX))
    print(f"PASS {name:18s} m={mode:2}  r={r0!s:6s} y={y0!s:6s} a={spin}")


if __name__ == "__main__":
    cases = [
        ("outer horizon", Q(9)/5, Q(1)/3, Q(3)/5, 2),
        ("inner horizon", Q(1)/5, -Q(2)/3, Q(3)/5, -3),
        ("stationary limit", Q(9)/5, Q(4)/5, Q(3)/4, 4),
        ("equator", Q(7)/3, Q(0), -Q(5)/8, -2),
        ("Schwarzschild", Q(2), Q(2)/7, Q(0), 5),
        ("r=0 off equator", Q(0), -Q(2)/5, -Q(1)/3, 2),
        ("complex r", Q(2, 1)/4, Q(1)/7, Q(7)/9, -4),
    ]
    for index, case in enumerate(cases):
        test_case(*case, seed=1729+index)
    print(f"All {len(cases)} coordinate tests passed in exact Q(i).")
