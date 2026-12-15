"""Integrate the projected source, check the radial ODE, and recover the EF coefficients."""
import argparse
import json
from math import comb
from pathlib import Path

from radial_solution import Pair, Rat, X, poly, word, integral_exact, verify_ode

DATA = Path(__file__).resolve().parent / "data"
DENOMINATOR = X**7 * (1-X**2)**4


def make_data():
    """Recompute each source from its incident fields, then solve by parity series."""
    from projected_source import modes, integrand, extract
    from radial_series import prepare, induct, qstr
    from radial_solution import close_piece

    def sources():
        for p, q in ((1, 1), (0, 2), (2, -1), (1, 0), (2, -2), (1, -1), (0, 0)):
            yield f"GG.{p}.{q}", 2, p + q, (7, 0, extract(p, q))
        for j, p, q, remove in modes():
            kind = "EE" if j == 2 else "GE"
            basis = "corrected" if remove else "separated"
            source = prepare(integrand(j, p, q, remove), j)
            yield f"{kind}.{p}.{q}.{basis}", j, p + q, source

    table = {}
    for label, j, m, source in sources():
        a, b, terms = source
        start, prefix, seq = induct(source, j, m)
        functions = []
        for k, row in enumerate(seq):
            low = [str(prefix[k][n]) for n in range(start)]
            high = [[qstr(row[i].p), qstr(row[i].q)] for i in range(2)]
            functions.append(close_piece(start, low, high).dump())
        table[label] = {
            "powers": [a, b],
            "source": [[[h, k, str(v)] for (h, k), v in sorted(row.items())] for row in terms],
            "solution": functions,
            "tail": [str(prefix[7-n][n]) if 7-n < len(prefix) else "0" for n in range(8)],
        }
    return table


def decode(s):
    return Rat(poly([word(x) for x in s]), DENOMINATOR)


def coefficients(record):
    """Read c_n multiplying b^(7-n) (i a)^n in the raw large-radius tail."""
    local = [word("0")] * 8
    # First fifteen Taylor coefficients suffice even with the apparent z^7 pole.
    atanh = sum((X**k / k for k in range(1, 16, 2)), poly([0]))
    analytic = sum((comb(n+3, 3)*X**(2*n) for n in range(8)), poly([0]))
    for d, (p, t) in enumerate(record["solution"]):
        rational = poly([word(z) for z in p])
        logarithmic = poly([word(z) for z in t])
        expansion = (rational + logarithmic * atanh) * analytic
        assert all(not expansion[i] for i in range(7))
        local[7-d] = expansion[14-d]
    return local


def verify(records):
    sectors = {"GG": 0, "EE": 0, "GE": 0}
    for label, rec in records.items():
        sector, p, q, *_ = label.split(".")
        j = 1 if sector == "GE" else 2
        powers = {"GG": [7, 0], "EE": [0, 3], "GE": [5, 3]}[sector]
        assert rec["powers"] == powers
        fields = [Pair(decode(p0), decode(t0)) for p0, t0 in rec["solution"]]
        assert len(fields) == len(rec["source"]) == {"GG": 7, "EE": 4, "GE": 6}[sector]
        verify_ode(j, int(p)+int(q), fields, integral_exact(rec))
        assert coefficients(rec) == [word(x) for x in rec["tail"]], label
        sectors[sector] += 1
    assert sectors == {"GG": 7, "EE": 14, "GE": 20}
    print("Closed radial equations passed. Seven GG, fourteen EE and twenty GE projections.")
    print("GG.1.1 tail at n=2:", records["GG.1.1"]["tail"][2])


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="Reconstruct in a fresh tree.")
    opts = parser.parse_args()
    if opts.rebuild:
        if DATA.exists():
            raise SystemExit("Use check.py --full to preserve the supplied coefficients.")
        DATA.mkdir(parents=True)
        table = make_data()
        (DATA / "radial.json").write_text(json.dumps(table, separators=(",", ":")),
                                           encoding="utf-8")
    verify(json.loads((DATA / "radial.json").read_text(encoding="utf-8")))


if __name__ == "__main__":
    main()
