"""Recompute the current from vacuum Einstein solutions and compare exact fractions.

Default runs three independent rays with the BL current cross-check.
--all adds the complete stored certificate. --exterior adds real power diagnostics.
These modes only read grid.json. They never replace any supplied file.
"""
import argparse
import sys
import time
from check import HERE, GRID, HOLD, F, expected, data, check_chart

sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE / "solver"))
from flux import linear, sample

EXTRA = [(0, 2, -2), (7, 3, -2), (4, 1, -3)]


def run(all_rays=False, exterior=False):
    start = time.perf_counter()
    for x, y, m in [(0, 1, 1), (1, 2, 2), (4, 1, 1), (-3, 4, 1)]:
        row = tuple(F(str(t)) for t in linear(x, y, m))
        norm = F(512 if m == 1 else 2048, 45)
        assert row == (0, norm*(y-F(m*x, 4)), 0)
    print("PASS linear currents", flush=True)
    rows = data()
    cases = EXTRA + (GRID+HOLD if all_rays else [])
    for n, ray in enumerate(cases, 1):
        row = tuple(F(str(t)) for t in sample(*ray, check_bl=ray in EXTRA))
        assert row == expected(*ray), (ray, row, expected(*ray))
        if ray in rows:
            assert row == rows[ray], (ray, row, rows[ray])
        check_chart(*ray, row)
        print("PASS", n, "/", len(cases), ray, "W2", row[-1], flush=True)
    if exterior:
        from diagnostics import verify
        verify()
    print("Checks finished in %.1f s" % (time.perf_counter()-start))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="also repeat all 34 stored evaluations")
    parser.add_argument("--exterior", action="store_true", help="also test the raw metric power table")
    args = parser.parse_args()
    run(args.all, args.exterior)
