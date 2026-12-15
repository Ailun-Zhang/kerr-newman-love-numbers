"""Winding of a mixed, spin-odd *log* with an extra m=3 tide on Kerr.

Use rational y=(a/M)^2 and eta=er+i ei. The input coefficients in the
monic harmonics are c31=-15 v/16 and c33=5 eta v^3/16, v=exp(-i psi).
The relative phase is fixed through a scan. The signs of spin use common
coordinate axes. The full calibration and choice of history are in S12.
"""

from fractions import Fraction as F
from math import isfinite


def coefficients(y, er, ei=0):
    """Return Re A, Im A, B, C for 264 times the reduced mixed coefficient."""
    y, er, ei = map(F, (y, er, ei))
    if not 0 < y < 1:
        raise ValueError("The spin-odd projection requires 0 < y < 1")
    scale = 56*(1-25*y)
    return scale*er, scale*ei, 42+264*y, 443*y-14


def winding(y, er, ei=0):
    """Exact winding relative to v. None denotes a circle through zero."""
    a, d, b, c = coefficients(y, er, ei)
    # P(t) = (a+i d) t^2 - b t + c, t=v^2. F=P(t)/v.
    # Eliminate t^2 between P and its reversed conjugate on the circle.
    delta = c*c - a*a - d*d
    if delta == 0:
        if a == c and d == 0 and 2*abs(c) >= b:
            return None
        return 1
    margin = delta**2 - b**2*((c-a)**2+d**2)
    if not margin:
        return None
    if margin < 0:
        return 1
    return -1 if delta > 0 else 3


def tolerance(y):
    """Sharp strict bounds on |eta| for every phase, net and local."""
    y = F(y)
    if not F(56, 179) < y < 1:
        raise ValueError("The unperturbed peak must retreat")
    limit = (179*y-56)/(1400*y-56)
    return limit, limit/3


def rows(y, eta, v):
    """Direct sum of the four positive-azimuth output rows of Eq. (S170)."""
    c20, c22, c31, c33 = -F(3, 4), F(3, 8), -15*v/16, 5*eta*v**3/16
    if isinstance(y, float):
        c20, c22 = float(c20), float(c22)
    return ((1568-6032*y)/1485*c20**2*c33
            + (896-155072*y)/1485*c22**2*c33
            - 128*(7+44*y)/1485*c20*c22*c31
            + 128*(14-443*y)/4455*c22**2*c31.conjugate())


def sampled_turn(y, er, ei=0):
    """Numerical comparison on finite meshes away from zeros."""
    import numpy as np

    v = np.exp(-2j*np.pi*np.linspace(0, 1, 4097))
    f = rows(float(y), complex(float(er), float(ei)), v)
    if float(np.min(np.abs(f))) <= 1e-6:
        return None
    steps = np.angle(f[1:]/f[:-1])
    if np.max(np.abs(steps)) >= 0.7:
        return None
    w = float(-np.sum(steps)/(2*np.pi))
    assert isfinite(w) and abs(w-round(w)) < 3e-13
    return round(w)


def check():
    import numpy as np

    assert tolerance(F(81,100)) == (F(809,9800), F(809,29400))
    assert winding(F(56,179),0) is None
    assert winding(F(4,33),1) is None
    y0 = F(81,100)
    limit, local = tolerance(y0)
    assert winding(y0,limit) is None
    assert winding(y0,limit-F(1,10**20)) == -1
    assert winding(y0,limit+F(1,10**20)) == 1
    assert winding(y0,-limit/2) == -1
    assert winding(y0, -F(443*y0-14,1400*y0-56)) is None
    # A=C with B>2|C| and a strictly linear polynomial are regular.
    assert winding(F(1,20), F(443*F(1,20)-14,56-1400*F(1,20))) == 1
    assert winding(F(1,25),7,5) == 1
    # At v=-i and eta negative the local test is saturated exactly.
    for eta, sign in ((-local,0),(-limit/2,1),(-limit/5,-1)):
        a, d, b, c = coefficients(y0, eta)
        x = 3*(a*a+d*d)+b*b-c*c+4*b*a+2*c*a
        assert (x>0)-(x<0) == sign
    exact = numeric = 0
    rng = np.random.default_rng(12741)
    for i in range(1,100):
        y = F(i,100)
        assert rows(y,F(1),F(1)) == -37*y/8
        for j in range(21):
            e = F(j,20)
            a, _, b, c = coefficients(y,e)
            plus, minus = a-b+c, a+b+c
            q = None if not plus or not minus else (-1 if plus>0 else (3 if minus<0 else 1))
            assert q == winding(y,e)
            exact += 1
        for er,ei in [(0,0),(1,0),*(rng.integers(-100,101, (6,2)).tolist())]:
            if (er,ei) not in [(0,0),(1,0)]:
                er,ei = F(er,100),F(ei,100)
            val = sampled_turn(y,er,ei)
            if val is not None:
                assert val == winding(y,er,ei), (y,er,ei,val)
                numeric += 1
    assert exact == 2079 and numeric >= 775
    print("Shape test passed:",exact,"rational real mixtures,",numeric,
          "resolved four-row phase scans and exact boundary tests.")
    print("At chi=0.9 strict limits on abs(eta) for all phases:",limit,local)


if __name__ == "__main__":
    check()
