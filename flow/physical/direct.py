import os

os.environ["KN_RADIAL_DEPTH"] = "4"
from sources import *


def channels(inputs):
    inc = solve_4d(inputs)
    G = E = zero
    # Cartesian growing moments -> separated basis at ell=m=6.
    for k, tg, te in ((6, unit, unit), (7, 2 * u / 7, u / 7), (8, 2 * u**2 / 15, 2 * u**2 / 25)):
        g0, e0 = inc.get(k, [zero, zero])
        G += tg * (g0 - q * e0)
        E += te * (e0 - q * g0)
    w = f.fmpq(5, 8)
    return [G - q * w * E, q * G - w * E]


def prediction():
    t = q**2
    C = (
        16
        * (
            (5852968 + 523864 * t - 659120 * t * t) * (-u * u)
            - (1 - t) * (70728 + 205786 * t + 67515 * t * t)
        )
        / 176891715
    )
    Fm = 16 * q * ((453024 - 116688 * t) * (-u * u) - (1 - t) * (8554 + 11683 * t)) / 10405395
    return [C, Fm]


def go():
    vals = channels([(2, 2, "G"), (2, 2, "G"), (6, 2, "G")])
    print("coupling", vals)
    rem = [v - w for v, w in zip(vals, prediction())]
    print("difference", rem)
    assert not any(rem)


if __name__ == "__main__":
    go()
