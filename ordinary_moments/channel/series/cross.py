"""Project cubic applied logarithms on separated modes in shifted BL coordinates."""

from project import *


def separated(l, m, sc, dep=None, trace=False):
    if dep is None:
        dep = min(D, l - abs(m))
    assert sc in ("E", "B")
    val = blank()
    spec = {}
    sign = 1 if sc == "E" else -1
    got = {}
    for k in range(l, max(abs(m), l - dep) - 1, -1):
        if k == l:
            e, f0 = one, sign * one
        else:
            # A positive chirality reads the bar potential, a negative one reads xi.
            e, f0 = [-co(polar(curv(val, l, m, h), k, m, h), l, k) for h in (-1, 1)]
        if not (e or f0):
            continue
        got[k] = e, f0
        spec[l - k] = ({k: e}, {k: f0})
        val, _ = calculate(blank(), l, m, spec)
    if trace:
        print("separation", l, m, got)
    return val


@lru_cache(None)
def incoming(l, m, p="E"):
    return separated(l, m, p)


def ml(l, m):
    """Potential pairing weight. On real gravitational modes W is the radial flux."""
    return (2 * l + 1) * integral(H(l, m) ** 2) / 2


def K(l, m, spin=2):
    h = Q(
        4**l * math.factorial(l + spin) * math.factorial(l - spin) * math.factorial(l) ** 2,
        math.factorial(2 * l + 1) * math.factorial(2 * l),
    )
    return (
        -((-1) ** spin)
        * u
        * m
        * h
        * math.prod(1 + u * u * (1 - Q(m * m, k * k)) for k in range(1, l + 1))
    )
