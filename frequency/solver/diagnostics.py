"""Optional checks of noncanonical r^-3 coefficients in the BL-RW power convention."""
from flux import solution, projected, h, sy

R = sy.Rational


def read(x, p, q, mp, mq):
    s = solution(x, p, q, mp, mq)
    _, rows, (gp, gq, gpq) = projected(s)

    def tail(i):
        return rows[(i, 1, 1), "tt", 2][1]

    assert tail(0) == 0
    linear = R(16, 15)*((mp+mq)*x-4*(p+q))
    c1 = tail(1)
    c2 = sy.expand(tail(2) - (gp+gq)*c1 - gpq*linear)
    norm = {(0, 1): 8, (0, 2): 8, (1, 1): 6, (2, -1): 24}[mp, mq]
    return c1/norm, -c2/norm


def target(x, p, q, mp, mq):
    x, p, q = R(x), R(p), R(q)
    k = -32*(1428*h+2101)/9261
    cross = -32*(1560*h+2347)/4725
    if (mp, mq) == (0, 2):
        assert p == 0
        odd = 1088*q/441 - 1952*x/735
        even = (8*(740880*h+1414451)*x*x/2083725
                - 64*(38430*h+42751)*x*q/231525 - k*q*q)
    elif (mp, mq) == (0, 1):
        assert p == 0 and q != 0
        odd = -8*x**2/(15*q) + 424*x/245 - 544*q/441
        even = (3*x**4/(2*q*q) - 6*x**3/(7*q)
                - 4*(463050*h+941761)*x*x/2083725
                + 32*(19215*h+3221)*x*q/231525 + k*q*q/2)
    elif (mp, mq) == (1, 1):
        assert p*q != 0
        odd = -1088*(p+q)/441 + 1952*x/735 - 8*x*x*(1/p+1/q)/45
        even = (k*(p*p+q*q) + cross*p*q
                + 32*(67830*h+78031)*x*(p+q)/231525
                - 8*(444528*h+920765)*x*x/1250235
                - 8*(60*h+47)*x*x*(p/q+q/p)/675
                - 32*x**3*(1/p+1/q)/21 - x**4/(p*q))
    elif (mp, mq) == (2, -1):
        assert p == 0 and q != 0
        odd = -16*x*x/(45*q) + 272*x/441 - 1088*q/441
        even = (x**4/(q*q) + 4*x**3/(3*q)
                - (128*h/3+R(167276416, 2083725))*x*x/24
                + 64*(3395*h+6652)*x*q/77175 + k*q*q)
    else:
        raise ValueError("Unlisted channel")
    return odd, even


def verify():
    rays = [(1, 0, 2, 0, 1), (-2, 0, 3, 0, 1), (4, 0, 1, 0, 1),
            (1, 0, 0, 0, 2), (1, 0, -2, 0, 2), (2, 0, 1, 0, 2),
            (4, 1, 1, 1, 1), (-3, 5, 2, 1, 1), (0, 1, -1, 1, 1),
            (1, 0, 2, 2, -1), (-3, 0, -1, 2, -1)]
    for ray in rays:
        direct = read(*ray)
        theory = target(*ray)
        assert all(sy.cancel(a-b) == 0 for a, b in zip(direct, theory)), (ray, direct, theory)
        print("PASS exterior", ray, flush=True)


if __name__ == "__main__":
    verify()
