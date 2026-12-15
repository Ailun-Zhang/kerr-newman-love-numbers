"""Independent four-dimensional checks of the 33 growth on Kerr-Newman.

The standard run compares all 28 exact growth entries to the neutral seed.
--full also recomputes the Einstein-Maxwell fields and four controls.
--points sends the CSV table of real rank losses to standard output.
"""

import argparse
import io
import json
import sys
from csv import DictWriter
from pathlib import Path

import sympy as sy

if not __debug__:
    raise SystemExit("Run with assertions.")

HERE = Path(__file__).resolve().parent
q, u, r, w, x, t = sy.symbols("q u r w x t")
U20, U22, U31, V20, V22, V31 = sy.symbols("U20 U22 U31 V20 V22 V31")
p = sy.Rational
b = 1 - q**2


def calc(tab):
    return sum((p(c) * u**a * q**h for a, h, c in tab), sy.Integer(0))


def direct(data, label):
    """Recover the two separated coordinates from raw metric data."""
    groups = [{"G": U22, "V": V22}, {"G": U22, "V": V22}, {"G": U31, "V": V31}]
    if label == "B":
        groups[0] = {"G": U20, "V": V20}
    assert len(data) == (6 if label == "A" else 8)
    result = sy.zeros(2, 1)
    for key, row in data.items():
        leg = sy.prod(g[tide] for g, tide in zip(groups, key))
        F = sy.zeros(2, 1)
        for k, a, c in [(3, 1, 1), (4, u / 2, u / 4), (5, 16 * u**2 / 81, 4 * u**2 / 81)]:
            mass, electric = map(calc, row["raw"][str(k)])
            F += sy.Matrix([a * (mass - q * electric), c * (electric - q * mass)])
        assert not sy.expand(F[0] - calc(row["g"]))
        assert not sy.expand(F[1] - calc(row["e"]))
        result += leg * F
    return result.applyfunc(sy.expand)


def seed(rows, label, variant):
    """Neutral log polynomials in seed units mapped to the same coordinates."""
    A = U20 - q * V20
    G = U31 - q * V31
    d = {
        "P": U22 - q * V22,
        "Q": V22 - q * U22,
        "A": A,
        "B": V20 - q * U20,
        "W": p(4, 3) * q * r * A,
        "G": G,
        "V": V31 - q * U31,
        "D": p(4, 5) * r**2 * q * G,
    }
    expected = sy.zeros(2, 1)
    for k, (typ, pol) in rows.items():
        if (label == "A") != (k[0] in "PQ"):
            continue
        if (variant == "omitW" and "W" in k) or (variant == "omitD" and "D" in k):
            continue
        normal = 2 if k[0] == k[1] else 1
        val = sy.prod(d[c] for c in k) * sum(p(v) * r ** int(j) for j, v in pol.items())
        expected[int(typ == "V")] += val / normal
    expected = expected.applyfunc(sy.expand)
    assert all(sy.degree(x0, r) <= 2 for x0 in expected)
    return expected.applyfunc(lambda h: sy.expand(b * h.subs(r * r, u * u / b)))


def same(a, c):
    assert all(sy.cancel(v) == 0 for v in (a - c)), (a - c).applyfunc(sy.factor)


def normalized_pair(v):
    """Common ratio, unit seed mass amplitude on each input."""
    repl = {
        U20: 1 + q * w,
        U22: 1 + q * w,
        U31: 1 + q * w,
        V20: w + q,
        V22: w + q,
        V31: w + q,
        u * u: -b * x,
    }
    return v.applyfunc(lambda h: sy.cancel(h.subs(repl) * p(31185, 8) / b**4))


def check(samples, rows, reference, variant):
    predicted = {}
    for key, values in samples.items():
        M = direct(values, key)
        if variant in ("omitW", "omitD"):
            M = M.applyfunc(lambda v: sy.cancel(v / b))
        if variant != "no_rot":
            same(M, seed(rows, key, variant))
        if variant == "free":
            same(M, reference[key])
        predicted[key] = M
    if variant == "fixed":
        R = normalized_pair(predicted["A"] - 2 * predicted["B"])
        same(
            R,
            sy.Matrix(
                [
                    8 * ((1285 * w * w - 2506) * x + 272 * w * w + 784),
                    -5
                    * (
                        (924 * q * w * w - 2442 * q - 1691 * w**3 + 2219 * w) * x
                        - 364 * w**3
                        - 1352 * w
                    ),
                ]
            ),
        )
    elif variant == "omitD":
        # This nonzero change cancels in A−2B for the common ratio.
        dA = normalized_pair(predicted["A"] - reference["A"])
        dB = normalized_pair(predicted["B"] - reference["B"])
        same(dA, 2 * dB)
        same(dB, sy.Matrix([3960 * w * x * q, 990 * x * q * (3 * w * w + 2)]))
    elif variant == "omitW":
        dB = normalized_pair(predicted["B"] - reference["B"])
        same(dB, sy.Matrix([0, -165 * x * q * (14 * w * w - 37)]))
    elif variant == "no_rot":
        dB = normalized_pair(predicted["B"] - reference["B"])
        same(
            dB,
            sy.Matrix(
                [
                    33 * x * (109 * w * w - 308) / 2,
                    -165 * x * (56 * w * w * q - 123 * w - 148 * q) / 4,
                ]
            ),
        )
    return predicted


def matrix(values):
    """Two physical octupole inputs with the same quadrupole ratio t."""
    table = sy.zeros(2, 2)
    for key, row in values.items():
        for i, label in enumerate(("g", "e")):
            table[i, int(key[-1] == "V")] += t ** key[:2].count("V") * calc(row[label])
    return table.applyfunc(lambda y: sy.expand(y.subs(u * u, -x * (1 - q * q))))


def row(v, tide, R, I):
    args = {q: v, t: tide}
    W = R.subs(args).applyfunc(sy.expand)
    Z = I.subs(args).applyfunc(sy.expand)
    det = sy.Poly(W.det(), x)
    roots = [s for s in sy.solve(det, x) if 0 < s < 1]
    assert len(roots) == 1
    root = roots[0]
    log = sy.Poly(Z.det(), x)

    def coeff(a):
        return [a.nth(i) for i in range(3)]

    assert det.eval(0) > 0 and det.eval(1) < 0
    assert all(h > 0 for h in coeff(log))
    G = W.subs(x, root)
    assert sy.simplify(G.det()) == 0
    if G[1, 1] != 0:
        rho = sy.cancel(-G[1, 0] / G[1, 1])
    else:
        rho = sy.cancel(-G[0, 0] / G[0, 1])
    assert all(not sy.simplify(u0) for u0 in G * sy.Matrix([1, rho]))
    out = {
        "q": v,
        "rho2": tide,
        "s_squared": sy.N(root, 27),
        "s": sy.N(sy.sqrt(root), 27),
        "chi": sy.N(sy.sqrt(root * (1 - v * v)), 27),
        "rho3": sy.N(rho, 27),
    }
    for tag, M in [("R", W), ("I", Z)]:
        for i in (0, 1):
            for j in (0, 1):
                for k in (0, 1):
                    out[f"{tag}{i}{j}_{k}"] = M[i, j].coeff(x, k)
    for tag, poly in [("detR", det), ("detI", log)]:
        for i, v0 in enumerate(coeff(poly)):
            out[f"{tag}_{i}"] = v0
    return out


def table(data):
    A = matrix(data["A"])
    B = matrix(data["B"])
    R, I = A - 2 * B, -A - 2 * B
    results = []
    for t0 in [p(0), p(1, 2), p(-1, 2)]:
        for q0 in [
            p(0),
            p(1, 10),
            p(1, 5),
            p(1, 4),
            p(2, 5),
            p(1, 2),
            p(3, 5),
            p(3, 4),
            p(4, 5),
            p(9, 10),
            p(19, 20),
            p(99, 100),
        ]:
            results.append(row(q0, t0, R, I))
    dest = io.StringIO()
    cw = DictWriter(dest, fieldnames=results[0].keys(), lineterminator="\n")
    cw.writeheader()
    cw.writerows(results)
    return dest.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--points", action="store_true")
    parser.add_argument(
        "--seed-rows", type=Path, default=HERE.parent / "orientation" / "kn_rows.json"
    )
    args = parser.parse_args()
    data = json.loads((HERE / "kn_4d_rows.json").read_text())
    if args.points:
        sys.stdout.write(table(data))
        return
    seed_data = json.loads(args.seed_rows.read_text())
    direct_data = check(data, seed_data, {}, "fixed")
    print("PASS independent growth table, 28 entries")
    if args.full:
        from mixed33_fields import collect

        for variation in ["fixed", "free", "omitD", "omitW", "no_rot"]:
            fresh = collect(variation)
            if variation == "fixed":
                assert fresh == data
            check(fresh, seed_data, direct_data, variation)
            print("PASS coupled 4D", variation, flush=True)
        assert table(data) == (HERE / "kn_4d_points.csv").read_text(encoding="ascii")
        print("PASS 36 direct-metric points")


if __name__ == "__main__":
    main()
