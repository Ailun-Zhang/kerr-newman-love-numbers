"""Exact checks of a forced transverse dipole, in units of neutral mass b=1.

The coefficient of each distinct amplitude label is taken once. The public
series modules use u=i*a, E for an electric gravitational wave, B for the
formal helicity difference, and V for an electric Maxwell wave.
"""

from pathlib import Path
import argparse
import os
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Run without -O to retain the field-equation checks.")

HERE = Path(__file__).resolve()
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parents[1] / "series"))

FRAME = ((3, 3, "V"), (3, -2, "V"), (4, 3, "E"))


def constant(f):
    """Reduce the polynomial coefficient ring modulo u, retaining all other variables."""
    return q.F(f.p % q.U, f.b)


def spinless(field):
    metric = q.sym(lambda i, j: constant(field[0][i][j]))
    return (metric,) + tuple(constant(value) for value in field[1:])


def static_solve(source, power, m):
    """Zero spin from the outset. No division by u and no transverse rotation.

    This solve is used only for the electrostatic example FRAME. The polar
    force constraint and the axial torque constraint must hold with the
    extra gravitational dipole set to zero. Every equation is checked.
    """
    residual = spinless(source)
    output = q.bare()
    for n in range(q.D + 1):
        k = power - n
        metric = q.solve_metric(q.sym(lambda i, j: -residual[0][i][j].at(n)), k, m)
        fields = tuple(q.solve_q(-v.at(n), k, m, {})[0] for v in residual[1:])
        row = q.scale_all((metric,) + fields, q.z**n)
        output = q.pair_add(output, row)
        linear = q.field_eq(dict(q.ebg), 1, row, power, m)
        residual = q.pair_add(residual, spinless(linear))
    q.verify(residual, ("static", power, m))
    return output


def static_reference():
    """Solve the three inputs, three pairs and final field at a=0."""
    h = q.Orbit(FRAME)
    h.hist = dict(q.ebg)
    for mask in sorted(range(1, 8), key=int.bit_count):
        m, power = h.ms[mask], h.powers[mask]
        if mask.bit_count() == 1:
            field = spinless(q.solid(*FRAME[mask.bit_length() - 1]))
        else:
            source = q.field_eq(h.hist, mask, q.bare(), power, m)
            field = static_solve(source, power, m)
        q.verify(spinless(q.field_eq(h.hist, mask, field, power, m)), (mask, power, m))
        if mask < 7:
            assert not any(v.dL() for v in [*sum(field[0], []), *field[1:]])
        h.fields[mask] = field
    output = q.logpart(h)
    values = [
        constant(q.co(q.project_all(output, 10, 4, 4, "E", chir), 10, 4))
        for chir in (-1, 1)
    ]
    assert not (values[0] - values[1])
    return values[0]


def gravity_growth(h, ell):
    """Read both normalized separated gravitational projections of a cubic log."""
    output = q.logpart(h)
    m, power = h.ms[7], h.powers[7]
    result = []
    for chir in (-1, 1):
        projection = q.project_all(output, power, ell, m, "E", chir)
        q.test_ode(projection, power, ell, m, "E")
        result.append(q.co(projection, power, ell))
    return tuple(result)


def dipole(field, index):
    return tuple(q.decode(v.at(index), 1).get(1, q.zero) for v in field[1:3])


def predicted_tilt():
    return (
        q.u**6 * q.Q(1864, 405405) - q.u**4 * q.Q(16948, 5775)
        + q.u**2 * q.Q(1696, 525) - q.one * q.Q(256, 525)
    )


def predicted_growth():
    return (
        -q.u**4 * q.Q(8683616, 1288287)
        + q.u**2 * q.Q(3171431584, 483107625)
        - q.one * q.Q(11405568, 17892875)
    )


def frame_test():
    assert q.D == 8
    h = q.solution(FRAME, incoming=q.solid)
    # Inspect the completed pair, independent of any internal pivot trace.
    pair = h.fields[3]
    assert h.powers[3] == 6 and h.ms[3] == 1
    assert not any(v.dL() for v in [*sum(pair[0], []), *pair[1:]])
    # In (y,w=i*phi), the axial basis X_A has curl -2Y at ell=1.
    # The xA metric is stored with one angular power removed.
    radial = pair[0][0]
    curl = radial[2].at(6).dy() - radial[1].at(6)
    tilt = -q.decode(curl, 1)[1] / 2
    assert not (tilt - predicted_tilt())
    c, cbar = dipole(pair, 5)
    assert not (c + cbar)
    expected = -q.u**4 * q.Q(352, 175) + q.u**2 * q.Q(64, 35) - q.one * q.Q(128, 525)
    assert not (c - expected)
    print("PASS V33 V3,-2 transverse shift and precession")

    growth, other = gravity_growth(h, 4)
    assert not (growth - predicted_growth()) and not (other - growth)
    # R_1 = sqrt(S) d_y + y/sqrt(S) d_w. The derivative on exp(3w)
    # supplies a factor 3. Only an ordinary leading harmonic is needed.
    incident = q.H(4, 3)
    rotated = q.t * incident.dy() + 3 * q.y * incident / q.t
    assert not (rotated - q.H(4, 4)).norm()
    reference = static_reference()
    assert not (reference + q.one * q.Q(8041984, 53678625))
    jump = constant(growth) - reference
    assert not (jump + q.one * q.Q(256, 525))
    assert not (constant(growth - tilt) - reference)
    print("PASS balanced G44 growth, static solve and rotation subtraction")


def cutoff_diagnostic():
    """An intentional short descent omits the k=-2 equation of the pair."""
    assert q.D == 6
    h = q.solution(FRAME, incoming=q.solid)
    short, other = gravity_growth(h, 4)
    assert not (short - other)
    assert not (predicted_growth() - short - predicted_tilt())
    print("PASS short-depth diagnostic: omitted rotation equals the all-spin difference")


def completion_test(first, expected):
    """The x^1 dipole of the log must come from the higher radiative waves."""
    assert q.D == 9
    legs = ((2, 2, first), (2, 2, first), (3, -3, "E"))
    h = q.solution(legs, incoming=q.solid)
    power = h.powers[7]
    assert h.ms[7] == 1 and power == 7
    rebuilt = q.bare()
    for ell in range(power, 1, -1):
        c, cbar = gravity_growth(h, ell)
        for label, weight in (("E", (c + cbar) / 2), ("B", (c - cbar) / 2)):
            if weight:
                # Future and past homogeneous waves agree through growing power.
                wave = q.org(ell, 1, label)
                rebuilt = q.pair_add(rebuilt, q.scale_all(wave, weight * q.z**(power - ell)))
    output = q.logpart(h)
    raw = dipole(output, power - 1)
    reconstructed = dipole(rebuilt, power - 1)
    assert all(not (v - expected) for v in raw + reconstructed)
    assert not any(dipole(output, power + 2))
    label = "G" if first == "E" else "V"
    print(f"PASS {label}22 {label}22 G3,-3: both induced dipoles from radiative waves")


def main():
    global q
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="include depth and running-dipole tests")
    parser.add_argument("--job", choices=("frame", "short", "completion"), help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.job is None:
        jobs = ["frame"] + (["short", "completion"] if args.full else [])
        for job in jobs:
            subprocess.run([sys.executable, "-B", str(HERE), "--job", job], check=True)
        return
    os.environ["DEPTH"] = {"frame": "8", "short": "6", "completion": "9"}[args.job]
    import solids as q

    if args.job == "frame":
        frame_test()
    elif args.job == "short":
        cutoff_diagnostic()
    else:
        completion_test("E", q.u**4 * q.Q(70656, 275) - q.u**2 * q.Q(10770944, 155925))
        completion_test("V", -q.u**4 * q.Q(848384, 121275) + q.u**2 * q.Q(109408, 40425))


if __name__ == "__main__":
    main()
