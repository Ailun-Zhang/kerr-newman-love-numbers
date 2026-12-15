"""Compute 27 labeled Einstein-Maxwell amplitudes for the two real azimuths."""

import os, sys, time, json
from pathlib import Path
from itertools import combinations_with_replacement, product

base = Path(__file__).resolve().parents[1] / "series"
os.environ["DEPTH"] = "11"
sys.path.insert(0, str(base))
import solids as f


def run(legs):
    d = sum(l for l, m, p in legs)
    assert sum(m for l, m, p in legs) == 3
    eta = sum(p in "VW" for l, m, p in legs) % 2
    magnet = (
        sum(p == "W" for l, m, p in legs) + d - 3
    ) % 2  # total parity relative to the measured degree
    tag = "V" if eta else "E"
    solution = f.solution(legs, incoming=f.solid)
    wave = f.logpart(solution)
    f.verify(f.field_eq(dict(f.ebg), 1, wave, d, 3), ("log", legs))
    ans = None
    for chir, sg in product((-1, 1), repeat=2):
        p = f.project_all(wave, d, 3, 3, tag, chir, sg)
        f.test_ode(p, d, 3, 3, tag, sg)
        ref = f.org(3, 3, tag)
        v = f.project_all(ref, 3, 3, 3, tag, chir, sg)
        assert not v.at(0) - f.one
        a = p.at(d - 3)
        tail = p - a * f.z ** (d - 3) * v
        assert not any(tail.at(k) for k in range(d + 4))
        b = tail.at(d + 4)
        assert not b + 2 * f.K(3, 3, 1 if eta else 2) * a
        signed = a * (-chir if magnet else 1)
        if ans is None:
            ans = signed
        else:
            assert not ans - signed
    assert not ans.b and not magnet
    assert all(not (i or j or k) for (i, j, n, k), c in ans.p.terms())
    return [tag, {int(n): str(c) for (i, j, n, k), c in ans.p.terms() if not (i or j or k)}]


def job(key):
    modes = {
        "P": (2, 2, "E"),
        "Q": (2, 2, "V"),
        "A": (2, 0, "E"),
        "B": (2, 0, "V"),
        "W": (1, 0, "W"),
        "G": (3, 1, "E"),
        "V": (3, 1, "V"),
        "D": (1, 1, "V"),
    }
    legs = [modes[j] for j in key]
    if key[0] in "PQ":
        l, m, t = legs[-1]
        legs[-1] = (l, -1, t)
    return run(tuple(legs))


if __name__ == "__main__":
    output = Path(__file__).with_name("kn_rows.json")
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    expected = json.loads(output.read_text(encoding="utf8"))
    groups = ["".join(x) + a for x in combinations_with_replacement("PQ", 2) for a in "GVD"] + [
        "".join(k) for k in product("ABW", "PQ", "GVD")
    ]
    assert set(groups) == set(expected)
    for key in groups:
        start = time.monotonic()
        row = job(key)
        assert json.loads(json.dumps(row)) == expected[key], (key, row)
        print(key, row, round(time.monotonic() - start, 2), flush=True)
    print("PASS 27 seed channels, independent decays, two helicities and two extreme components")
