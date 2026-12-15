"""Independent rational Green and direct checks of the low-mode tables.
Use --full for a complete fresh metric calculation alongside cubic/calculation.
"""

import argparse, math, sys, os, subprocess, tempfile
from pathlib import Path
from fractions import Fraction as F

R = F
HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.dont_write_bytecode = True
if not __debug__:
    raise SystemExit("Run without -O. Verification uses exact assertions.")
sys.path.insert(0, str(HERE))
from static_inputs import old_kernel, read


def add(p, k, v):
    if v:
        p[k] = p.get(k, R(0)) + v
    if not p.get(k):
        p.pop(k, None)


def adj(l, m, high, top, s=2):
    start = l + s if high else s - l - 1
    lo = 0 if high else -1 - top
    z = {start: {0: R(1)}}
    for n in range(start - 1, lo - 1, -1):
        den = (n - l - s) * (n + l - s + 1)
        v = {}
        for k, x in z[n + 1].items():
            add(v, k, 2 * (n + 1) * (n + 1 - s) * x / den)
            add(v, k + 1, 2 * (n + 1) * m * x / den)
        for k, x in z.get(n + 2, {}).items():
            add(v, k + 2, (n + 1) * (n + 2) * x / den)
        z[n] = v
    return z


def residue(S, P):
    z = {}
    for a, row in enumerate(S):
        for n, v in row.items():
            for b, c in P.get(-int(n) - 1, {}).items():
                add(z, a + b, R(str(v)) * c)
    return {i: str(x) for i, x in sorted(z.items()) if i <= len(S) - 1}


def dg(n, l):
    return (n - l + 2) * (n + l + 3)


def direct(rows, l, m):
    S = [{int(j): F(c) for j, c in d.items()} for d in rows]
    Y = [{} for _ in S]
    Z = [{} for _ in S]
    hi, lo = l - 2, -l - 3

    def val(d, i, n):
        return d[i].get(n, F(0)) if i >= 0 else F(0)

    def op(d, n, i):
        return (
            dg(n, l) * val(d, i, n)
            - 2 * (n + 1) * (n + 3) * val(d, i, n + 1)
            + 2 * m * (n + 1) * val(d, i - 1, n + 1)
            - (n + 2) * (n + 1) * val(d, i - 2, n + 2)
        )

    def comm(d, n, i):
        return (
            (2 * n + 5) * val(d, i, n)
            - 4 * (n + 2) * val(d, i, n + 1)
            + 2 * m * val(d, i - 1, n + 1)
            - (2 * n + 3) * val(d, i - 2, n + 2)
        )

    for i, row in enumerate(S):
        for n in range(max(max(row, default=hi), hi), lo - 1, -1):
            if dg(n, l):
                Z[i][n] = -op(Z, n, i) / dg(n, l)
            else:
                assert op(Z, n, i) == 0
            diff = val(S, i, n) - op(Y, n, i) - comm(Z, n, i)
            if dg(n, l):
                Y[i][n] = diff / dg(n, l)
            else:
                Z[i][n] = diff / (2 * n + 5)
    alpha = [d[hi] for d in Z]
    beta = [d[lo] for d in Z]
    h = F(
        2 ** (2 * l) * math.factorial(l + 2) * math.factorial(l - 2) * math.factorial(l) ** 2,
        math.factorial(2 * l + 1) * math.factorial(2 * l),
    )
    k = [0] + [2 * m * h * e for e in alpha[:-1]]
    for j in range(1, l + 1):
        for n in range(len(k) - 1, 1, -1):
            k[n] += F(j * j - m * m, j * j) * k[n - 2]
    second = [-(2 * l + 1) * (x - y) for x, y in zip(beta, k)]
    return alpha, beta, second


def parse(row):
    return {int(j): F(v) for j, v in row.items() if F(v)}


def nz(a):
    return {i: F(v) for i, v in enumerate(a) if v}


def check_entry(row, m, l, bound):
    assert len(row) == max(bound + l + 2, 0)
    assert all(n + int(k) <= bound - 2 and int(k) >= -l - 3 for n, j in enumerate(row) for k in j)
    high = parse(residue(row, adj(l, m, True, bound - 2)))
    low = parse(residue(row, adj(l, m, False, bound - 2)))
    assert not high, (m, l, high)
    if not row:
        assert not low
        return {}, {}
    a, b, c = direct(row, l, m)
    assert not any(c) and nz(a) == {n: v / (2 * l + 1) for n, v in low.items()}
    return nz(a), nz(b)


def check(data):
    prior = read(data / "static.json")
    assert set(prior) == {"33", "53", "55"}
    cases = read(data / "modes.json")
    assert len(cases) == 4 and {(v["mp"], v["corrected"]) for v in cases} == {
        (j, c) for j in (1, 2) for c in (False, True)
    }
    counts = {"pair": 0, "cubic": 0, "insertions": 0}
    for record in cases:
        mp = record["mp"]
        m = 2 * mp + 1
        for key, degree, az in [("cross", 5, mp + 1), ("same", 4, 2 * mp)]:
            if record["corrected"] and key == "same":
                continue
            group = record[key]
            assert set(map(int, group)) == set(range(az, 15 - degree))
            for L, row in group.items():
                a, b = check_entry(row, az, int(L), degree)
                assert not a and not b
                counts["pair"] += 1
        assert set(map(int, record["cubic"])) == set(range(m, 8))
        for L, row in record["cubic"].items():
            l = int(L)
            a, b = check_entry(row, m, l, 7)
            counts["cubic"] += 1
            if l != m:
                assert not a and not b
                if (l, m) == (5, 3):
                    assert F(prior["53"]["growth"]) == F(prior["53"]["decay"]) == 0
                continue
            norm = F(4, l * (l - 1))
            scalar_growth = {j: v * norm for j, v in a.items()}
            scalar_decay = {j: v * norm for j, v in b.items()}
            H = prior[f"{l}{m}"]
            wanted = {0: F(H["growth"])}
            if m == 3:
                wanted[2] = F(3, 4) * wanted[0]
            assert scalar_growth == wanted
            factor = [F(0), 2 * m * F(H["decay"])] + [F(0)] * 14
            for j in range(1, l):
                for n in range(15, 1, -1):
                    factor[n] += factor[n - 2] * F(j * j - m * m, j * j)
            if m == 3:
                for n in range(15, 1, -1):
                    factor[n] += factor[n - 2] * F(3, 4)
            assert scalar_decay == nz(factor)
            if record["corrected"]:
                measured = record["metric"]
                assert parse(measured["growth"]) == scalar_growth
                assert parse(measured["decay"]) == scalar_decay
                if m == 3:
                    assert parse(measured["raw53"]) == {
                        j + 2: 7 * v for j, v in scalar_decay.items()
                    }
                    assert parse(measured["solid53"]) == {
                        j + 2: F(21, 2) * v for j, v in scalar_decay.items()
                    }
                print(
                    f"m={m} growth and decay agree with the direct metric. Static k = {H['decay']}."
                )
    rows = read(data / "additions.json")
    seen = set()
    for rec in rows:
        t, m = rec["remaining"]
        J, M = rec["pair"]
        kind = rec["branch"]
        key = (t, m, M, rec["corrected"], J, kind)
        assert key not in seen
        seen.add(key)
        bound = t + (J if kind == "grow" else -J - 1)
        assert set(map(int, rec["source"])) == set(range(m + M, 6))
        for L, row in rec["source"].items():
            a, b = check_entry(row, m + M, int(L), bound)
            counts["insertions"] += 1
            assert not a and not b
    expected = {
        (t, m, M, flag, J, kind)
        for t, m, M, flag in (
            (3, 1, 2, True),
            (2, 1, 2, False),
            (3, 1, 4, True),
            (2, 2, 3, False),
            (3, 1, 2, False),
            (3, 1, 4, False),
        )
        for kind in ("grow", "decay")
        for J in range(M, t + 6 if kind == "decay" else 8 - t)
    }
    assert seen == expected
    assert counts == dict(pair=46, cubic=16, insertions=110), counts
    print("Verified source projections:", counts)
    print("Both Green residues checked on", sum(counts.values()), "source arrays.")


def rebuild():
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONIOENCODING="utf-8",
    )
    with tempfile.TemporaryDirectory(prefix="kerr_low_modes_") as root:
        home = Path(root)
        subprocess.run(
            [sys.executable, "-B", str(HERE / "generate.py")], cwd=home, env=env, check=True
        )
        for name in ("modes.json", "additions.json"):
            if read(home / name) != read(DATA / name):
                raise ValueError(name + " differs from the archive")
            print("Fresh solution agrees with", name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument(
        "--prior", type=Path, metavar="ROUTE_A", help="Trusted earlier RN route_a program."
    )
    args = parser.parse_args()
    check(DATA)
    if args.prior:
        assert old_kernel(args.prior) == read(DATA / "static.json")
        print("All three static references agree with the earlier RN vertex.")
    if args.full:
        rebuild()
    print("All requested low-mode checks passed.")


if __name__ == "__main__":
    main()
