"""Circular m=0 times m=0. Work over Q[ia/M,Q/M] through the resonant power.
This script reads only ../solver/{bl,stationary}.py and the local check modules.
"""
from __future__ import annotations
import argparse
import itertools
import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Checks require assertions. Run without -O.")
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "solver"))
for key in ("USE_U", "USE_Q"):
    os.environ.pop(key, None)
import stationary as st
import blocks
import weyl

assert st.spin.p == st.U and st.charge.p == st.Q
assert st.D == 7


def components(data):
    return [item for row in data[0] for item in row] + data[1]


def transfer(data):
    """Exchange only sparse Laurent coefficients times (1-y^2)^4 with blocks.py."""
    values = []
    for field in components(data):
        t = field.norm()
        poly = t.p * st.sp(t.b+4)
        values.append([[int(k) for k in key]+[str(v)] for key,v in poly.terms()])
    return values


def quadrupole(value):
    """P2 projection of the full order-seven scalar source."""
    t = value.norm()
    assert t.b >= 0
    poly = t.p * st.S**t.b * (3*st.Y**2-1)
    out = st.ctx.constant(0)
    for (n, y, u, q), v in poly.terms():
        assert n == 7
        if not y % 2:
            out += st.ctx.term(5*v/(2*(int(y)+1)), (0,0,int(u),int(q)))
    return out


def neutral_example(value):
    t = value.norm()
    poly = t.p * st.S**t.b
    component = sum((v*st.Y**int(y) for (n,y,u,q),v in poly.terms()
                     if n == 7 and u == 2 and q == 0), st.ctx.constant(0))
    y = st.Y
    target = -2696*y**6/7 + 70624*y**4/105 - 73848*y**2/245 + st.f.fmpq(14864,3675)
    assert component == target


def solve_mixed(first, second, check_blocks=None):
    src = st.cross(first, second, 0, 0)
    trace = []
    mixed, _, log = st.solve_fields(4, 0, src, trace_input=trace)
    assert not log
    assert not any(components(st.plus(src, st.eq(mixed, 4, 0))))
    before = trace[0]
    assert not quadrupole(before[0][0][0])
    assert not quadrupole(before[1][0])
    if check_blocks:
        if check_blocks == "GG":
            neutral_example(before[0][0][0])
        blocks.inspect(check_blocks, dict(first=transfer(first), second=transfer(second),
                                          mixed=transfer(mixed), source_n7=transfer(before)))


def columns(k):
    ell = k if k >= 0 else -k-1
    if ell % 2:
        return [(ell,4), (ell,8)]
    gravity = 0 if k >= 0 else (2 if ell == 0 else 3)
    return [(ell,gravity), (ell,6)]


def homogeneous(d):
    out = {}
    for k in range(d, d-8, -1):
        for ell, slot in columns(k):
            trace = []
            field, rec, log = st.solve_fields(d, 0, spec="none", add_free={k:(ell,slot)},
                                               trace_input=trace)
            assert not log and not any(components(st.eq(field,d,0)))
            assert not any(st.level(field,n) for n in range(d-k))
            assert st.level(field,d-k)
            assert rec[k][1][ell,slot].p == st.one
            if d == 4:
                assert not quadrupole(trace[0][0][0][0])
                assert not quadrupole(trace[0][1][0])
            out[k,ell,slot] = field
    return out


def all_columns():
    for k in range(-5,5):
        free = st.solve({}, k, 0, 11)[1]
        assert len(free) == 2 and all(e == columns(k)[0][0] for e,_ in free)
        if k in (-2,-3):
            assert st.solve({}, k, 0, 11, log=True)[1] == free
    linear = homogeneous(2)
    outputs = homogeneous(4)
    assert len(linear) == len(outputs) == 16
    used, excluded = 0, 0
    for i,j in itertools.combinations_with_replacement(linear,2):
        if i[0]+j[0] < -3:
            excluded += 1
            continue
        solve_mixed(linear[i],linear[j])
        used += 1
    assert (used,excluded) == (76,60)
    print("PASS 16 linear and 16 mixed columns, 76 relevant pairs, 60 excluded by power")


def sectoral_control(gravity):
    """The identical solver must detect the known nonzero 02 obstruction."""
    probe = st.solve_fields(2, 2, spec="G")[0]
    src = st.cross(gravity, probe, 0, 2)
    regular, _, log = st.solve_fields(4, 2, src)
    spin, charge = st.u, st.q
    common = st.f.fmpq(256,15)*spin**2*(1-charge**2-3*spin**2)
    assert not log["g"] - common*(1+charge**2/4)
    assert not log["A"] - common*(5*charge/8)
    hlog = st.plus(*(st.scale(st.generator(k, 2, 2),v*st.z**7) for k,v in log.items()))
    assert not any(components(st.eq(hlog, 4, 2)))
    effect = st.scale(st.plus(st.eq(hlog, 5, 2), st.scale(st.eq(hlog, 3, 2), -1)),
                      st.f.fmpq(1,2))
    assert not any(components(st.plus(src,st.plus(st.eq(regular, 4, 2),effect))))
    print("PASS nonzero 02 control, including the derivative of the logarithm")


def main(full=False):
    weyl.verify()
    gravity = st.solve_fields(2, 0, spec="G")[0]
    electric = st.solve_fields(2, 0, spec="E")[0]
    solve_mixed(gravity, gravity, "GG")
    solve_mixed(gravity, electric, "GE")
    solve_mixed(electric, electric, "EE")
    print("PASS circular source and all 14 equations at n=7 for GG, GE, EE")
    if full:
        all_columns()
        sectoral_control(gravity)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="also span the homogeneous data")
    main(parser.parse_args().full)

