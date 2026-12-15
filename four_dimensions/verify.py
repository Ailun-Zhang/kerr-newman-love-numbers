"""Check the two Kerr reversals with exact rational arithmetic.

Default mode uses only the Python standard library. Full mode regenerates the
Einstein-Maxwell fields in temporary storage with the sibling computation modules.
"""

import argparse, sys, os, json, math, subprocess, tempfile
from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal, localcontext

if not __debug__:
    raise SystemExit("Use Python without -O. Exact checks use assertions.")
HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
from static_inputs import regenerate


def read(name):
    return json.loads((HERE / "data" / name).read_text(encoding="utf8"))


def poly(p):
    return {int(j): Q(x) for j, x in p.items() if Q(x)}


def add(d, k, v):
    if v:
        d[k] = d.get(k, Q(0)) + v
    if k in d and not d[k]:
        del d[k]


def accumulate(out, left, right):
    for i, c in left.items():
        for j, d in right.items():
            add(out, i + j, c * d)


def scale(a, c):
    return {n: v * c for n, v in a.items() if v * c}


def kernel(l, s):
    return Q(
        (-1) ** s * 4**l * math.factorial(l + s) * math.factorial(l - s) * math.factorial(l) ** 2,
        math.factorial(2 * l + 1) * math.factorial(2 * l),
    )


def transfer(a, l, m, s):
    b = {k + 1: v * 2 * m * kernel(l, s) for k, v in a.items()}
    for j in range(1, l + 1):
        for n, v in list(b.items()):
            add(b, n + 2, v * Q(j * j - m * m, j * j))
    return b


def green(S, L, l, m, s, high):
    # Polynomial adjoint when high, monic decaying adjoint otherwise.
    start = l + s if high else s - l - 1
    last = 0 if high else s - L - 1
    h = {start: {0: Q(1)}}
    for n in range(start - 1, last - 1, -1):
        d = (n - l - s) * (n + l - s + 1)
        z = {}
        for k, v in h[n + 1].items():
            add(z, k, 2 * (n + 1) * (n + 1 - s) * v / d)
            add(z, k + 1, 2 * m * (n + 1) * v / d)
        for k, v in h.get(n + 2, {}).items():
            add(z, k + 2, (n + 1) * (n + 2) * v / d)
        h[n] = z
    result = {}
    for a, row in enumerate(S):
        for n, x in row.items():
            for k, v in h.get(-1 - n, {}).items():
                add(result, a + k, v * x)
    return result


def radial(source, L, l, m, s, growth_only=False):
    """Independent solution of L(Y+Z log r)=S at both resonant powers."""
    S = [poly(row) for row in source]
    n0 = l - s
    n1 = n0 if growth_only else -l - s - 1
    assert len(S) == L - s - n1 + 1, (L, l, m, s, len(S))
    assert all(a + n <= L - s and n >= n1 for a, row in enumerate(S) for n in row)
    A = scale(green(S, L, l, m, s, False), Q(1, 2 * l + 1))
    if not growth_only:
        assert not green(S, L, l, m, s, True)
    Y = [{} for row in S]
    Z = [{} for row in S]

    def v(p, i, n):
        return p[i].get(n, Q(0)) if i >= 0 else Q(0)

    def lower(p, i, n):
        return (
            -2 * (n + 1) * (n + 1 + s) * v(p, i, n + 1)
            + 2 * m * (n + 1) * v(p, i - 1, n + 1)
            - (n + 1) * (n + 2) * v(p, i - 2, n + 2)
        )

    def comm(i, n):
        return (
            (2 * n + 2 * s + 1) * v(Z, i, n)
            - (4 * n + 4 + 2 * s) * v(Z, i, n + 1)
            + 2 * m * v(Z, i - 1, n + 1)
            - (2 * n + 3) * v(Z, i - 2, n + 2)
        )

    for i, row in enumerate(S):
        for n in range(L - s, n1 - 1, -1):
            D = (n + s - l) * (n + s + l + 1)
            if D:
                Z[i][n] = -lower(Z, i, n) / D
            else:
                assert not lower(Z, i, n)
            b = v(S, i, n) - lower(Y, i, n) - comm(i, n)
            if D:
                Y[i][n] = b / D
            else:
                Z[i][n] = b / (2 * n + 2 * s + 1)
    assert A == {i: row[n0] for i, row in enumerate(Z) if row.get(n0)}
    if growth_only:
        return A, {}
    B = {i: row[n1] for i, row in enumerate(Z) if row.get(n1)}
    assert B == transfer(A, l, m, s), (l, m, s, A, B)
    return A, B


def additions(rows, s):
    expected = set()
    for t in ((3,) if s == 1 else (2, 6)):
        for kind in ("grow", "decay"):
            lo = 2 if s == 1 else 4
            hi = 6 if s == 1 else (10 - t if kind == "grow" else t + 6)
            for j in range(lo, hi + 1):
                expected.add((t, j, kind))
    for record in rows:
        t, j, side = record.get("probe", 3), record["degree"], record["branch"]
        expected.remove((t, j, side))
        degree = t + (j if side == "grow" else -1 - j)
        a, b = radial(record["source"], degree, 3 * s, 3 * s, s)
        assert not a and not b
    assert not expected


def check_maxwell(static):
    d = read("electromagnetic.json")
    data = d["metric"]
    assert d["input"] == dict(E31="1", B21="-8/15", E11="8/25")
    assert not (-Q(4, 75) - Q(8, 15) / 2 + Q(8, 25))
    assert set(map(int, d["quadratic"])) == set(range(2, 13))
    for k, row in d["quadratic"].items():
        a, b = radial(row, 6, int(k), 2, 2)
        assert not a and not b
    assert set(map(int, d["cubic"])) == set(range(3, 10))
    for k, row in d["cubic"].items():
        l = int(k)
        a, b = radial(row, 9, l, 3, 1)
        # The odd mode amplitude is specified on i Im Phi instead of V.
        assert a == scale(poly(data["alpha"].get(k, {})), (-1) ** (l + 1))
        if l == 3:
            assert b == poly(data["beta"])
    # Convert each measured separated wave into solid potentials.
    reconstructed = {}
    for L, v in data["alpha"].items():
        for l, (e, t) in data["mix"][L].items():
            assert not (e and t)
            accumulate(reconstructed.setdefault(l, {}), poly(v), poly(e or t))
    assert reconstructed == {k: poly(v) for k, v in data["alpha_solid"].items()}
    a = poly(data["alpha"]["3"])
    assert a == scale({0: 288, 2: -100, 4: -4553}, Q(32, 3378375))
    assert reconstructed["3"] == {0: Q(1024, 375375), 2: -Q(2432, 433125), 4: Q(5536, 675675)}
    assert a[0] == Q(static["growth"]) and a[0] * kernel(3, 1) == Q(static["decay"])
    additions(d["additions"], 1)
    print("Maxwell: 11 metric pair harmonics, 7 cubic harmonics, 10 free pair controls passed.")
    print("  Separated V33, solid V33 and retarded-subtracted decay verified.")


def check_gravity(static):
    d = read("gravity.json")
    e = {}
    for j, p in d["input_basis"].items():
        for k, x in p.items():
            add(e, int(k), Q(x) * Q(d["incident"][j]))
    assert e == {6: 1}
    assert set(map(int, d["source"])) == set(range(6, 11))
    for k, row in d["source"].items():
        l = int(k)
        a, b = radial(row, 10, l, 6, 2, l > 6)
        assert a == scale(poly(d["applied"].get(k, {})), Q((-1) ** l * l * (l - 1), 4))
        if l == 6:
            assert b == scale(poly(d["beta"]), Q(15, 2))
    e = {}
    for j, dj in d["output_basis"].items():
        for k, x in dj.items():
            accumulate(e.setdefault(k, {}), poly(d["applied"][j]), {int(j) - int(k): Q(x)})
    assert e == {k: poly(v) for k, v in d["solid"].items()}
    a = poly(d["applied"]["6"])
    assert a == {0: -Q(53888, 8423415), 2: -Q(8513408, 16081065)}
    assert e["6"] == {0: a[0], 2: Q(53824, 765765)}
    assert a[0] == Q(static["growth"]) and a[0] * kernel(6, 2) == Q(static["decay"])
    additions(d["additions"], 2)
    print("Gravity: 66 source, 4 higher growth harmonics and 20 free pair controls passed.")
    print("  Solid input, separated and solid 66 growth, and the metric decay verified.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--full",
        action="store_true",
        help="Recompute both sets of field equations in temporary storage.",
    )
    p.add_argument(
        "--prior",
        type=Path,
        metavar="ROUTE_A",
        help="Trusted checkout of the earlier RN route_a program.",
    )
    args = p.parse_args()
    static = read("static.json")
    check_maxwell(static["Maxwell"])
    check_gravity(static["gravity"])
    with localcontext() as ctx:
        ctx.prec = 48
        a = ((2 * (25 + Decimal(328441).sqrt())) / 4553).sqrt()
        b = (Decimal(8841) / 731621).sqrt()
        assert 0 < b < a < 1
        print(f"Positive response zeros: Maxwell {a:.15f}, gravity {b:.15f}")
    if args.prior:
        assert regenerate(args.prior) == static
        print("Earlier static inputs agree.")
    if args.full:
        env = dict(
            os.environ,
            OMP_NUM_THREADS="1",
            OPENBLAS_NUM_THREADS="1",
            MKL_NUM_THREADS="1",
            PYTHONDONTWRITEBYTECODE="1",
            PYTHONIOENCODING="utf8",
        )
        with tempfile.TemporaryDirectory(prefix="spin_reversals_") as work:
            for run in ("electromagnetic", "gravity"):
                subprocess.run(
                    [sys.executable, "-B", str(HERE / (run + ".py"))], cwd=work, env=env, check=True
                )
                filename = run + ".json"
                assert json.loads((Path(work) / filename).read_text(encoding="utf-8")) == read(
                    filename
                )
                print(filename, "matches the archived results.", flush=True)
    print("All requested checks passed.")


if __name__ == "__main__":
    main()
