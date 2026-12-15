"""Electric G/E quadrupole anchor times highest-multipole probe, direct KN check."""

from higher import *
import json, time


def proj(leg0, legl):
    import math

    cs = f.fmpq(
        4**LL * math.factorial(LL + 2) * math.factorial(LL - 2),
        math.factorial(2 * LL + 1) * math.factorial(2 * LL),
    )
    mult = unit
    for j in range(1, LL + 1):
        mult *= j**2 * (1 + u**2 - q**2) - u**2 * LL**2
    assert not mult.p % (1 - Q**2)
    mult = F(mult.p // (1 - Q**2))
    r0 = f.fmpq(LL - 1, LL + 2)
    z = 8 * LL * LL * u**2 * cs * mult * (1 if leg0 == "G" else -q)
    return {
        "g": z * (1 + r0 * q * q if legl == "G" else -(1 + r0) * q),
        "A": z * ((1 + r0) * q if legl == "G" else -q * q - r0) / 2,
    }


def test():
    start = time.perf_counter()
    out = {}
    hs = {}
    for m in [0, LL]:
        for a in ("G", "E"):
            hs[m, a] = solve_fields(m if m else 2, m, spec=a)[0]
    for anchor in ("G", "E"):
        for probe in ("G", "E"):
            v = xcross(hs[0, anchor], hs[LL, probe])
            _, rec, lg = solve_fields(LL + 2, LL, v)
            q0 = proj(anchor, probe)
            dif = {k: str((lg.get(k, zero) - q0[k]).norm()) for k in ("g", "A")}
            print(LL, anchor, probe, dif, round(time.perf_counter() - start, 2), flush=True)
            out[anchor + probe] = {"direct": {k: str(x) for k, x in lg.items()}, "diff": dif}
    with open(f"test_l{LL}.json", "w") as fo:
        json.dump(out, fo, indent=1)
    assert all(x == "0" for a in out.values() for x in a["diff"].values())


if __name__ == "__main__":
    test()
