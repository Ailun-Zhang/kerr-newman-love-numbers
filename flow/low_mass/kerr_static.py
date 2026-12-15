"""Zero spin from the outset vs the punctured Kerr limit. No spin division."""

import argparse
import collections
import json
import math
from pathlib import Path

import kerr_frames as f

ks = f.ks


def compute(tri, out):
    q = f.q
    ell, az = out
    h = q.Orbit(tuple((l, m, "E") for l, m in tri))
    h.hist = dict(q.ebg)
    for i in sorted(range(1, 8), key=int.bit_count):
        m, power = h.ms[i], h.powers[i]
        if i.bit_count() == 1:
            val = f.static(q.solid(*tri[i.bit_length() - 1], "E"))
        elif i.bit_count() == 2:
            pair = tuple(t for k, t in enumerate(tri) if i & (1 << k))
            val = f.pairfield(pair, False)
        else:
            source = q.field_eq(h.hist, i, q.bare(), power, m)
            val = f.static_solve(source, power, m)
        f.q.verify(f.static(q.field_eq(h.hist, i, val, power, m)), (tri, i))
        h.fields[i] = val
    log = q.logpart(h)
    powers = h.powers[7]
    raw = [
        f.constant(q.co(q.project_all(log, powers, ell, az, "E", s), powers, ell)) for s in (-1, 1)
    ]
    assert not raw[0] - raw[1]
    factor = math.prod(math.factorial(n) for n in collections.Counter(tri).values())
    return raw[0] / factor


def tilt_at_zero(tri, out):
    q = f.q
    ell, m = out
    answer = q.zero
    for index, (l, a) in enumerate(tri):
        pair = tri[:index] + tri[index + 1 :]
        b = m - a
        if abs(b) != 1 or l != ell:
            continue
        _T, R, _c = f.frame(pair, True)
        Y = q.H(1, b)
        H = q.H(l, a)
        v = b * Y * H.dy() - a * Y.dy() * H
        decoded = q.decode(v, m)
        assert all(i == ell for i in decoded)
        answer += f.constant(R) * decoded.get(ell, q.zero)
    return answer / math.prod(math.factorial(n) for n in collections.Counter(tri).values())


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--series")
    ap.add_argument("--output", type=Path)
    ns = ap.parse_args()
    ks.initialize(ns.series, 8)
    f.q = ks.s
    results = []
    for fam, status, tri, out in ks.grades():
        if status not in ("transverse", "direct"):
            continue
        A = compute(tri, out)
        T = tilt_at_zero(tri, out)
        if fam in ("2222", "2224"):
            assert not A, (fam, tri, out, A)
        print(fam, tri, out, A, T, flush=True)
        results.append(
            {
                "family": fam,
                "applied": tri,
                "measured": out,
                "static": f.default(A),
                "tilt": f.default(T),
                "corrected": f.default(A + T),
            }
        )
    if ns.output:
        ns.output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
