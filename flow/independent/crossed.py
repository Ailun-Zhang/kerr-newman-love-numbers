"""Check the crossed calibration in S7 with an independent growth recurrence.
Uses the stationary linear response for the interval boundary data.
No cubic decay formula is imposed in the full field equations.
Start with python crossed.py, numpy is the only nonstandard dependency.
"""

import math
from orbit import p, run, frac, inv

fc = math.factorial
rows = {
    (0, 2): [(1, 1), (16, 15), (32, 49), (416, 1323), (3040, 22869), (5120, 99099)],
    (0, 3): [(1, 1), (15, 14), (40, 63), (320, 1089), (7360, 61347)],
    (1, 1): [(1, 1), (1, 2), (4, 25), (12, 245), (32, 2205), (32, 7623), (512, 429429)],
    (1, 2): [(1, 1), (8, 15), (8, 49), (64, 1323), (320, 22869), (5120, 1288287)],
    (1, 3): [(1, 1), (15, 28), (10, 63), (50, 1089), (800, 61347)],
}


def beta(u, b2, m, l, j):
    h = frac((-1) ** j * 4**l * fc(l + j) * fc(l - j) * fc(l) ** 2, fc(2 * l + 1) * fc(2 * l))
    return 2 * u * m * h * math.prod(b2 + u * u - frac(u * u * m * m, k * k) for k in range(1, l + 1)) % p


def cross(u, M, Q, g, e, ht, kt, add=0):
    b2 = (M * M - Q * Q) % p
    raw = run(u, M, Q, g, e, test=(ht, kt), add=add, deep=(add == 0))

    def dec(i, l):
        row = rows[i, l]
        # Raw terms already multiplied by b for this charge. Each chirality gives identical growth up to parity.
        a = sum(frac(w, d) * u**n * int(raw[l + n][i]) for n, (w, d) in enumerate(row)) % p
        b = sum(frac(w, d) * (-u) ** n * int(raw[l + n][i + 2]) for n, (w, d) in enumerate(row)) % p
        assert a == (-1) ** (l + 1) * b % p
        return a * beta(u, b2, -1, l, 2 - i) % p

    g3 = (dec(0, 3) - frac(10, 3) * u * dec(0, 2)) % p
    e1 = dec(1, 1)
    e3 = (dec(1, 3) - frac(5, 3) * u * dec(1, 2) + 3 * u * u * e1) % p
    if add == 0:
        d1g, d1e = map(int, raw[-2][:2])
        d2g, d2e = map(int, raw[-3][:2])
        d3g, d3e = map(int, raw[-4][:2])
        # Remove the log translation before reading the b-weighted seed decays.
        g2obs = 2 * (d2g + 3 * u * d1g) % p
        e2obs = 2 * (d2e + frac(3, 2) * u * d1e) % p
        g3obs = 2 * (d3g - 6 * u * u * d1g) % p
        e3obs = 2 * (d3e + frac(3, 2) * u * u * d1e) % p
        diff = [
            (x - y) % p
            for x, y in zip([g2obs, e2obs, g3obs, e3obs, 2 * d1e], [dec(0, 2), dec(1, 2), g3, e3, e1])
        ]
        print("crossed beta residuals after centering", diff, flush=True)
        assert not any(diff)
    rawpair = frac((M * g - Q * e) * g3 - (M * e - Q * g) * e3, b2)
    correction = frac(-15 * u * u * Q * e1 * (M * g - Q * e), 2 * b2 * M)
    cent = (rawpair + correction) % p
    d1, d2 = run(u, M, Q, g, e, add=add, deep=(add == 0))
    d1, d2 = (M * d1 - Q * d2) % p, (M * d2 - Q * d1) % p
    direct = frac(
        (M * ht - Q * kt) * d1 * beta(u, b2, 3, 3, 2) - (M * kt - Q * ht) * d2 * beta(u, b2, 3, 3, 1), b2
    )
    residual = (cent + 15 * direct) % p
    print(
        (u, M, Q, g, e, ht, kt, add),
        "direct",
        direct,
        "cross",
        cent,
        "residual",
        residual,
        "residual uncentered",
        (-correction + residual) % p,
        flush=True,
    )
    assert residual == 0


if __name__ == "__main__":
    if p == 1000003:
        for args in [
            (5, 1, 0, 0, 1, 0, 1),
            (7, 1, 0, 1, 0, 1, 0),
            (3, 5, 3, 0, 1, 1, 0),
            (3, 5, 3, 0, 1, 0, 1),
            (2, 5, 3, 1, 1, 1, -3),
            (7, 13, -5, 2, -3, 3, 0),
            (3, 5, 3, 0, 1, 1, 0, 197),
        ]:
            cross(*args)
    else:
        assert p == 1000033
        ii = 350504
        assert (ii * ii + 1) % p == 0
        for a, Q, M, g, e in [
            (2, 3, 5, 0, 1),
            (4, -5, 13, 2, -3),
            (441333, 1551, 1, 0, 1),
            (454429, 280212, 1, 0, 1),
        ]:
            for hh, kk in [(1, 0), (0, 1)]:
                cross(a * ii % p, M, Q, g, e, hh, kk)
