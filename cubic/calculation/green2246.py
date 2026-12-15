"""Two direct Green projections on the 2246 source arrays.
Usage: python green2246.py [data directory]
Python standard library only. Only source coefficients enter the two projections.
"""

from pathlib import Path
from fractions import Fraction as Q
from collections import defaultdict
import sys

if not __debug__:
    raise RuntimeError("Run without -O.")
from reference import DATA, neutral, read, static_table


def adjoint(j, poly):
    # In the seed r variable, with b=1 and u=i a, the formal adjoint has
    # powers 6+j and j-7. The small adjoint needs only three coefficients.
    top = 6 + j if poly else j - 7
    end = 0 if poly else top - 2
    P = {top: {0: Q(1)}}
    for n in range(top - 1, end - 1, -1):
        den = (n - 6 - j) * (n + 7 - j)
        v = defaultdict(Q)
        for k, a in P[n + 1].items():
            v[k] += 2 * (n + 1) * (n + 1 - j) * a / den
            v[k + 1] += 12 * (n + 1) * a / den
        for k, a in P.get(n + 2, {}).items():
            v[k + 2] += (n + 1) * (n + 2) * a / den
        P[n] = {k: a for k, a in v.items() if a}
    return P


def residue(source, P):
    result = defaultdict(Q)
    for v, row in enumerate(source):
        for n, y in row.items():
            for k, x in P.get(-1 - int(n), {}).items():
                result[k + v] += x * Q(y)
    return {k: y for k, y in result.items() if y}


def check(source, j, alpha=Q(0)):
    assert j in (1, 2)
    assert all(v + int(n) <= 8 - j for v, row in enumerate(source) for n in row)
    assert residue(source, adjoint(j, False)) == ({0: 13 * alpha} if alpha else {})
    assert not residue(source, adjoint(j, True))


def main(data=DATA):
    table = static_table(data)
    cases = read("channels_u15.json", data)
    assert {tuple(r["input"]) for r in cases} == {(1, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 1)}
    assert len(cases) == 3
    for r in cases:
        G, E = neutral(r["input"], table)
        for species, j, alpha in (("G", 2, Q(15, 2) * G), ("E", 1, E)):
            source = r[species]["source"]
            assert len(source) == 16
            check(source, j, alpha)
            print(r["input"], species, "growth =", alpha, "independent source residue = 0")
    for path, total, n in (("decaying.json", 48, 7), ("growing.json", 16, 16)):
        records = read(path, data)
        assert len(records) == total
        for row in records.values():
            assert len(row["source"]) == n
            check(row["source"], row["spin"])
    leak = read("leak_u14.json", data)
    assert len(leak) == 6
    for row in leak:
        for species, j in (("G", 2), ("E", 1)):
            assert len(row[species]) == 15
            check(row[species], j)
    print("PASS 164 Green projections on 82 source arrays")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else DATA)
