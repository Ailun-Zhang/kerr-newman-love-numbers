"""Check the charged formula and independence of homogeneous fields directly.
All spin and charge powers are exact. For linear columns the variation is decaying,
so the pair of two variations first enters at grade <= -1-3 = -4."""

from stationary import *
import contextlib, json


def expected(x, y):
    z = pref = f.fmpq(256, 15) * u**2 * (1 - q * q - 3 * u * u) * (1 if x == "G" else -q)
    return {
        "g": z * (1 + q * q / 4 if y == "G" else -5 * q / 4),
        "A": z * (5 * q / 4 if y == "G" else -q * q - f.fmpq(1, 4)) / 2,
    }


def calc_log(h, k, extra=None, verbose=False):
    S = cross(h, k, 0, 2)
    H, rc, log = solve_fields(4, 2, S, add_free=extra)
    if verbose:
        print("mixed free", {j: rc[j][0] for j in rc if rc[j][0]})
    return {j: log.get(j, zero) for j in ("g", "A")}, rc


def compare(z0, z1):
    dif = {i: (z1[i] - z0[i]).norm() for i in z0}
    return {k: str(x) for k, x in dif.items() if x}


def form(x):
    return {j: str(y) for j, y in x.items()}


def run_check():
    assert spin.p == U and charge.p == Q
    mat = {}
    res = {}
    free = {}
    for m in [0, 2]:
        for tag in ["G", "E"]:
            zc, rc, _ = solve_fields(2, m, spec=tag)
            mat[m, tag] = zc
            free[m] = [(k, key) for k, v in rc.items() for key in v[0]]
        print("free", m, free[m], flush=True)
    result = {}
    for x in ("G", "E"):
        for y in ("G", "E"):
            log, rc = calc_log(mat[0, x], mat[2, y], verbose=True)
            res[x, y] = log
            e = compare(log, expected(x, y))
            print("base", x, y, e, flush=True)
            assert not e
            result[x + y] = form(log)
    diff = {}
    for m in [0, 2]:
        for k, key in free[m]:
            zc, rc2, _ = solve_fields(2, m, spec="G", add_free={k: key})
            for tag in ("G", "E"):
                h = [zc, mat[2 - m, tag]]
                if m:
                    h.reverse()
                z2, rec = calc_log(*h)
                ref = res["G", tag] if not m else res[tag, "G"]
                dv = compare(ref, z2)
                diff[f"{m}/{k}/{key}/{tag}"] = dv
                print("variation", m, k, key, tag, dv, flush=True)
    for k, v in rc.items():
        if k <= 0:
            continue
        for key in v[0]:
            z3, _ = calc_log(mat[0, "G"], mat[2, "G"], {k: key})
            dv = compare(res["G", "G"], z3)
            diff[f"second/{k}/{key}"] = dv
            print("homogeneous", k, key, dv, flush=True)
    with open("direct.json", "w") as h:
        json.dump(dict(base=result, variations=diff), h, indent=2)
    print("nonzero variations", sum(bool(v) for v in diff.values()), "of", len(diff), flush=True)


if __name__ == "__main__":
    run_check()
