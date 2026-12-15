"""Check low-azimuth cubic Kerr tides directly in the 4D metric.

With --full solve all four principal configurations through radial grade 11.
Add --variations for a second dipole prescription and a signed-mode stress test.
Use --tilted for the additional tilted and spinning-frame examples.
Run --static in a fresh process to set the spin to zero before the solve.
"""

import argparse
import os

if not __debug__:
    raise SystemExit("Use Python without -O.")

PRINCIPAL = {
    "direct": ((2, 2), (2, 2), (3, -1)),
    "equator": ((2, 0), (2, 2), (3, 1)),
    "octupole": ((2, 2), (2, 2), (3, -3)),
    "quadrupole": ((2, 2), (3, -1), (3, -3)),
}

TILTED = {
    "control": ((2, 0), (2, 1), (2, 1)),
    "inclined": ((2, 0), (2, 1), (3, 2)),
    "inclined21": ((2, 2), (3, -3), (3, 2)),
    "inclined22": ((2, -1), (3, -3), (3, 2)),
    "inclined33": ((2, 2), (2, -1), (3, 2)),
    "inclined32": ((2, 2), (2, -1), (3, -3)),
}
ALL = {**PRINCIPAL, **TILTED}

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--full", action="store_true", help="run the principal cases")
ap.add_argument("--case", choices=ALL, action="append", help="one test, repeatable")
ap.add_argument("--variations", action="store_true", help="stress-test the principal cases")
ap.add_argument("--tilted", action="store_true", help="run the tilted controls")
ap.add_argument(
    "--static", action="store_true", help="Schwarzschild directly, all cases by default"
)
ap.add_argument("--verbose", action="store_true", help="show all indicial solves")
args = ap.parse_args()

# The degree of the truncated polynomial ring is fixed at import.
os.environ["USE_Q"] = "0"
if args.static:
    os.environ["USE_U"] = "0"
else:
    os.environ.pop("USE_U", None)
os.environ["KN_RADIAL_DEPTH"] = "11"

from geom import D, one, plus, scale, z, zero
from kerr_center import (
    Ufield,
    centered,
    check_readout,
    radial,
    spin_restored,
    tilt_readout,
    translate_test,
)
from kerr_metric import Qrat, experiment, mode, u

assert D == 11 and bool(u) != args.static


def target(label):
    """Reference monomial growth at the measured degree, x=chi^2."""
    x = -u * u
    if args.static and label in TILTED:
        return (
            one
            * {
                "control": Qrat(0),
                "inclined": Qrat(-112, 891),
                "inclined21": Qrat(-1792, 1485),
                "inclined22": Qrat(-448, 1485),
                "inclined33": Qrat(-1568, 891),
                "inclined32": Qrat(-3136, 297),
            }[label]
        )
    return {
        "direct": 128 * (14 - 443 * x) / 4455,
        "equator": -128 * (44 * x + 7) / 1485,
        "octupole": 896 * (51 * x + 2) / 297,
        "quadrupole": -256 * (31557 * x**2 - 5557 * x - 252) / 467775,
        "control": 8 * (3 * x - 4) / 45,
        "inclined": 4 * (3359 * x - 932) / 4455,
        "inclined21": -64 * (98904 * x**2 + 10429 * x - 5364) / 93555,
        "inclined22": -16 * (123801 * x**2 + 125749 * x + 8892) / 93555,
        "inclined33": -8 * (8533 * x + 3356) / 4455,
        "inclined32": 16 * (1023 * x + 1396) / 1485,
    }[label]


def transfer(l, m):
    """Reference -2 K. Never used in the field solve."""
    val = 2 * u * m * {2: Qrat(8, 15), 3: Qrat(8, 105)}[l]
    for j in range(1, l + 1):
        val *= 1 + u * u * (1 - Qrat(m * m, j * j))
    return val


def measure(wav, logs, d, m, ell):
    # Remove *every* complete incident wave before measuring a decay.
    tail = wav
    for l, amp in logs.items():
        if l > 0:
            future = mode(l, m, (d - l) % 2)
            tail = plus(tail, scale(future, -amp * z ** (d - l)))
    if ell == 3 and abs(m) == 1:
        read = centered(tail, d, m)
    elif ell == 2 and abs(m) == 1:
        read = spin_restored(tail, d, m)
    else:
        read = radial(Ufield(tail), d + ell + 1, m, ell)
    return read


def verify(label, sign=1, center=0, vary=False):
    triple = tuple((ell, m * sign) for ell, m in ALL[label])
    d, m = map(sum, zip(*triple))
    ell = 3 if d == 7 else 2
    assert d + ell + 1 <= D
    logs, wav = experiment(triple, center, vary, args.verbose)
    alpha = logs.get(ell, zero)
    assert not (alpha - target(label)), (label, alpha)
    assert all(k > 0 or -k - 1 <= ell for k in logs)
    for j in range(max(2, abs(m)), ell + 1):
        delta = logs.get(-j - 1, zero) - transfer(j, m) * logs.get(j, zero)
        assert not delta, (label, j, delta)
    beta = logs.get(-ell - 1, zero)
    if ell == 3 and abs(m) < 3:
        beta -= 10 * u * logs.get(-3, zero) / 3
    observed = measure(wav, logs, d, m, ell)
    assert not (observed - beta), (label, observed, beta)
    if label == "octupole":
        ref = sign * 512 * u * (4 + 3 * u * u) * (126 - 21185 * u * u + 92976 * u**4) / 280665
        assert not (beta - ref)
    print("PASS", label, triple, "alpha", alpha, "paired decay", beta, flush=True)
    return logs


def equal(first, second, sign):
    assert first.keys() == second.keys()
    for k, v in first.items():
        assert not (second[k] - (1 if k > 0 else sign) * v), (k, first, second)


def main():
    todo = dict.fromkeys(args.case or [])
    if args.full or args.variations:
        todo.update(PRINCIPAL)
    if args.tilted:
        todo.update(TILTED)
    if not todo and args.static:
        todo.update(ALL)
    if args.static and args.variations:
        ap.error("--variations is for the spinning problem")
    if not todo or args.full:
        check_readout()
        tilt_readout()
        for block in ((2, 2, 1, 3), (2, 2, -1, 3), (3, -3, 1, 2), (3, -1, -1, 2)):
            translate_test(*block)
        print("Full translation checks passed", flush=True)
    results = {}
    for label in todo:
        values = verify(label)
        if args.variations and label in PRINCIPAL:
            equal(values, verify(label, 1, 1), 1)
            equal(values, verify(label, -1, 1, True), -1)
        results[label] = values
    if "direct" in results and "equator" in results:
        comb = results["direct"][3] - 2 * results["equator"][3]
        assert not (comb - 128 * (56 + 179 * u * u) / 4455)
        print("Selected 33 combination", comb)
    print("PASS", len(todo), "cubic 4D cases", flush=True)


if __name__ == "__main__":
    main()
