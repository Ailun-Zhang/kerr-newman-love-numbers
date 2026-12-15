"""Verify the stationary Kerr-Newman mixed response in four dimensions.

The default mode substitutes the released metric and Maxwell jets into all
equations. --full repeats the indicial solves in a private scratch directory.
"""

from __future__ import annotations
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Checks require assertions. Run without -O.")
ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
sys.dont_write_bytecode = True
sys.path.insert(0, str(ROOT / "solver"))
for key in ("USE_U", "USE_Q", "ANCHOR", "LMAX"):
    os.environ.pop(key, None)
import certificate as c


def read(name):
    return json.loads((DATA / name).read_text(encoding="utf8"))


def unpack(rows):
    """The stored rows are the tensor coefficients times S^4."""
    assert len(rows) == 20
    fields = []
    for row in rows:
        coeff = {tuple(j): c.f.fmpq(a) for j, a in row}
        assert len(coeff) == len(row)
        fields.append(c.F(c.ctx.from_dict(coeff), -4).norm())
    metric = [fields[j : j + 4] for j in range(0, 16, 4)]
    assert all(not (metric[i][j] - metric[j][i]) for i in c.I for j in c.I)
    return metric, fields[16:]


def verify_jets():
    data = read("bl_fields.json")
    legs = {}
    for label, rows in data["linear"].items():
        mode, species = int(label[0]), label[1]
        leg = unpack(rows)
        assert not any(c.maps(c.eq(leg, 2, mode))), label
        reference = c.lintest(mode, species)
        assert c.serial(reference) == rows
        legs[label] = leg
    assert len(legs) == 4
    for name, row in data["quadratic"].items():
        a, b = name
        val, lg = unpack(row["metric"]), unpack(row["log"])
        source = c.cross(legs["0" + a], legs["2" + b], 0, 2)
        assert not any(c.maps(c.eq(lg, 4, 2)))
        deriv = c.scale(c.plus(c.eq(lg, 5, 2), c.scale(c.eq(lg, 3, 2), -1)), c.f.fmpq(1, 2))
        assert not any(c.maps(c.plus(c.plus(source, c.eq(val, 4, 2)), deriv))), name
        pred = c.expected(a, b)
        assert row["beta"] == c.form(pred)
        assert row["ricci"] == str(pred["g"] * c.f.fmpq(5, 2))
        assert row["maxwell"] == str(pred["A"] * (-5))
        wanted = c.plus(*(c.scale(c.generator(k, 2, 2), x * c.z**7) for k, x in pred.items()))
        assert c.serial(wanted) == row["log"]
    assert set(data["quadratic"]) == {"GG", "GE", "EG", "EE"}
    print("Four incident and four mixed jets satisfy all 14 equations, including log derivatives.")


def channels():
    q, u = c.q, c.u
    direct = read("direct.json")
    assert len(direct["variations"]) == 36
    assert not any(direct["variations"].values())
    for ell in range(2, 6):
        table = read(f"test_l{ell}.json")
        assert set(table) == set(direct["base"])
        nf = math.factorial
        h = c.f.fmpq(4**ell * nf(ell + 2) * nf(ell - 2) * nf(ell) ** 2, nf(2 * ell + 1) * nf(2 * ell))
        ratio = c.f.fmpq(ell - 1, ell + 2)
        # u = i a. The k=ell factor cancels the b^2 in the charge basis.
        fact = h * 8 * ell**2 * u**2
        for k in range(1, ell):
            fact *= 1 - q * q + u * u * (1 - c.f.fmpq(ell**2, k * k))
        for leg, row in table.items():
            left = fact * (1 if leg[0] == "G" else -q)
            vals = (
                (1 + ratio * q * q, (1 + ratio) * q)
                if leg[1] == "G"
                else (-(1 + ratio) * q, -q * q - ratio)
            )
            assert row["direct"] == {"g": str(left * vals[0]), "A": str(left * vals[1] / 2)}
            assert row["diff"] == {"g": "0", "A": "0"}
            if ell == 2:
                assert row["direct"] == direct["base"][leg]
    print("16 sectoral input combinations and 36 homogeneous variations match the prediction.")


def rebuild():
    with tempfile.TemporaryDirectory(prefix="kn-exterior-") as tmp:

        def run(name, out=None, **env):
            print("Regenerating", name, env, flush=True)
            p = subprocess.run(
                [sys.executable, "-B", str(ROOT / name)],
                cwd=tmp,
                env={**os.environ, **env},
                check=True,
                capture_output=True,
                text=True,
            )
            if out:
                actual = json.loads((Path(tmp) / out).read_text(encoding="utf8"))
                assert actual == read(out), out
            return p.stdout

        run("solver/certificate.py", "bl_fields.json")
        run("solver/check.py", "direct.json")
        run("solver/helical.py")
        run("solver/magnetic.py")
        run("solver/nonkerr.py")
        run("solver/reverse.py")
        for ell in range(2, 6):
            run("sectoral/check_more.py", f"test_l{ell}.json", LMAX=str(ell))
        for anchor, ell in [(3, 2), (4, 2), (5, 2), (6, 2), (3, 3)]:
            run("sectoral/external.py", ANCHOR=str(anchor), LMAX=str(ell))
        print("Full four-dimensional regeneration and independent perturbations passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also solve for all jets from scratch")
    options = parser.parse_args()
    verify_jets()
    channels()
    if options.full:
        rebuild()
