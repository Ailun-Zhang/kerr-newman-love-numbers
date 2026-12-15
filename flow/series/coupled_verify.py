"""Direct charged Ernst solution and subtraction of all induced regular waves.

Here b=1, M²=1+Q². The spin u=i a/b is an indeterminate. The applied
waves alone use the 1st-order field map. Pair and triple wave equations
are solved on the charged background. No adjoint or Love data in those solves.
"""

from solids import *
from contextlib import contextmanager
from fractions import Fraction


def vdiv(a, m):
    return ((s * a[0]).dy() - m * a[1] / s).norm()


def vcurl(a, m):
    return (a[1].dy() - m * a[0]).norm()


def residual_x(h, m, k):
    a, hb = h[0][0], h[0][1:]
    if k == -1:
        trace = s * h[1][1] - h[2][2] / s
        vals = decode(trace + 2 * vdiv(hb, m), m)
        a = sum((H(l, m) * v / (4 - 2 * l * (l + 1)) for l, v in vals.items()), zero)
    else:
        a = a / (2 * (k + 1))
    if k:
        v = (hb[0] - a.dy()) / k
        w0 = (hb[1] - m * a) / k
    else:
        tr = s * h[1][1] - h[2][2] / s
        div0 = vdiv(h[1][1:], m) - y * (h[1][1] + h[2][2] / s**2)
        div1 = vdiv(h[2][1:], m)
        grad = decode((tr - 4 * a) / 2, m)
        curl = decode(vcurl([div0, div1], m), m)
        g = sum((-H(l, m) * v / (l * (l + 1)) for l, v in grad.items()), zero)
        b = sum((H(l, m) * v / (l * (l + 1) * (l - 1) * (l + 2)) for l, v in curl.items()), zero)
        v = g.dy() + m * b / s
        w0 = m * g + s * b.dy()
    return [a.norm(), (s * v).norm(), (-w0 / s).norm()]


def gauge(x, k, m, M, Qc):
    def part(i, j):
        return sum(
            (
                x[t0] * der(h0[i][j], w[i] + w[j], t0, 0)
                + h0[i][t0] * der(x[t0], k + 1 - w[t0], j, m)
                + h0[j][t0] * der(x[t0], k + 1 - w[t0], i, m)
                for t0 in I
            ),
            zero,
        )

    dh = sym(part)

    def pot(q):
        return (x[0] * q.dx(0) + x[1] * q.dy()).norm()

    return (dh,) + tuple(pot(v) for v in (q0 * M, qb0 * M, q0 * Qc, qb0 * Qc))


def restore_history(M, Qc):
    desired = (h0, q0 * M, qb0 * M, q0 * Qc, qb0 * Qc)
    ebg.clear()
    verify(field_eq(ebg, 0, desired, 0, 0), "background")


@contextmanager
def charged(M, Qc):
    assert M * M - Qc * Qc == 1
    if not Qc:
        yield
        return
    restore_history(M, Qc)
    try:
        yield
    finally:
        restore_history(Q(1), Q(0))


def boost(val, M, Qc):
    h, g, f, a, b = val
    return h, M * g + Qc * a, M * f + Qc * b, Qc * g + M * a, Qc * f + M * b


@lru_cache(None)
def apply_wave(l, m, b, M, Qc, cart=False):
    # Construct in the neutral solution basis before using the charged equations.
    basis = solid if cart else org
    gs = "E" if b in "EV" else "B"
    es = "V" if b in "EV" else "W"
    gg = basis(l, m, gs)
    ee = basis(l, m, es)
    val = pair_add(scale_all(gg, M if b in "EB" else -Qc), scale_all(ee, M if b in "VW" else -Qc))
    return boost(val, M, Qc)


def matches(log, d, m, M, Qc):
    original = log
    inc = {}
    target = None
    restore = bare()
    for n in range(D + 1):
        k = d - n
        part = tuple(decode(h.at(n), m) for h in log[1:])
        if any(part):
            grades = set().union(*(set(h) for h in part))
            assert len(grades) == 1 and next(iter(grades)) in (k, -k - 1), (k, grades)
            if k < 0:
                assert k == -m - 1, (k, m)
                target = [v.get(m, zero) for v in part]
                assert not (target[0] - target[1]) and not (target[2] - target[3])
                target = target[::2]
                print("observed", target, flush=True)
                break
            a, b, c, e = (v.get(k, zero) for v in part)
            row = [(a + b) / 2, (a - b) / 2, (c + e) / 2, (c - e) / 2]
            inc[k] = dict()
            for mode, amp in zip("EBVW", row):
                if not amp:
                    continue
                inc[k][mode] = amp
                ref = scale_all(apply_wave(k, m, mode, M, Qc), amp * z**n)
                log = pair_add(log, scale_all(ref, -1))
                restore = pair_add(restore, ref)
            print("running", k, inc[k], flush=True)
        g = sym(lambda j, k: log[0][j][k].at(n))
        if any(any(t0) for t0 in g):
            xi = residual_x(g, m, k)
            v = scale_all(gauge(xi, k, m, M, Qc), z**n)
            restore = pair_add(restore, v)
            log = pair_add(log, scale_all(v, -1))
        verify(
            (sym(lambda i, j: log[0][i][j].at(n)),) + tuple(p.at(n) for p in log[1:]),
            ("subtraction", n, k),
        )
    with charged(M, Qc):
        verify(field_eq(dict(ebg), 1, restore, d, m), "full induced field")
        verify(field_eq(dict(ebg), 1, original, d, m), "full logarithmic field")
    return inc, target


def experiment(M, Qc, levels=(2, 2, 6), kinds="EEE", cart=True):
    triple = tuple((ell, 2, k) for ell, k in zip(levels, kinds))
    waves = {w0: apply_wave(*w0, M, Qc, cart) for w0 in triple}
    driver = lambda *ind: waves[ind]
    start = time.time()
    with charged(M, Qc):
        h = solution(triple, incoming=driver)
    print("solved", triple, M, Qc, round(time.time() - start, 2), flush=True)
    m = h.ms[7]
    d = h.powers[7]
    norm = math.prod(math.factorial(triple.count(w)) for w in set(triple))
    return matches(scale_all(logpart(h), Q(1, norm)), d, m, M, Qc)


def predict(M, Qc):
    q = Qc / M
    t = q * q
    x = -(u * u) / (M * M)
    a = (
        16
        * ((5852968 + 523864 * t - 659120 * t * t) * x - (1 - t) * (70728 + 205786 * t + 67515 * t * t))
        / 176891715
    )
    b = 16 * q * ((453024 - 116688 * t) * x - (1 - t) * (8554 + 11683 * t)) / 10405395
    norm = (
        12
        * u
        * Q(1024, 1486485)
        * M**6
        * math.prod((1 + u**2 * (1 - Q(36, i * i))) for i in range(1, 6))
    )
    return [norm * a, norm * b]
