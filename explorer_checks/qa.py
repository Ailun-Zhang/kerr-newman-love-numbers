"""Compare the offline HTML to the local release and exercise its browser UI.

Examples
    python -B qa.py --browser chrome
    python -B qa.py --browser chrome --browser msedge --screenshots DIR

Requirements for QA only: Python, NumPy, mpmath, Node, Playwright JS, browser.
The offline figure itself is index.html and has no such dependencies.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
from mpmath import mp

HERE = Path(__file__).resolve().parent
HTML = HERE / "index.html"
if not HTML.is_file():
    HTML = HERE.parent / "docs" / "index.html"
DEFAULT_RELEASE = next(
    (base for base in HERE.parents if (base / "flow" / "orientation" / "full.py").is_file()),
    HERE.parent,
)
DEGREES = (0, 1, 15, 36, 45, 89, 90, 91, 123, 157, 179, 180, 181, 225, 269, 270,
           271, 315, 359, 360)
sys.dont_write_bytecode = True


def scalar(x):
    return None if x is None else float(x)


def pair(z):
    return [float(z.real), float(z.imag)]


def phase_curve(p, h, kappa, r, wind):
    """Independently unwrap a dense phase grid, without the HTML factorization."""
    if wind is None:
        return None
    psi = np.linspace(0.0, 2 * np.pi, 1441)
    z = np.exp(-1j * psi)
    z[::360] = [1, -1j, -1, 1j, 1]
    response = float(p)*z.real + 1j*float(h)*z.imag + float(kappa*r*r)*z**3
    phase = np.unwrap(np.angle(response))
    shift = -np.rad2deg(phase-phase[0])/3
    if abs(shift[-1] - wind*120) > 1e-8:
        raise ArithmeticError("Phase grid failed to resolve this test circle")
    return shift[::4]


def kerr_reference(full, orientation):
    """Evaluate physical mixed/full kernels and independent reduced-map values."""
    star = mp.sqrt(mp.mpf(56)/179)
    tests = []
    for chi in (mp.mpf(0), mp.mpf(".2"), mp.mpf(".42"), star-mp.mpf(".00001"),
                star, star+mp.mpf(".00001"), mp.mpf(".56"), mp.mpf(".7"),
                mp.mpf(".9"), mp.mpf(".999")):
        _, p, h, kappa = full.pure_gravity(chi, 0)
        real, imag = full.radii(chi)
        if chi == star:
            p, real = mp.mpf(0), None
        radii = [("weak", mp.mpf(0)), ("finite", mp.mpf("1.2")),
                 ("finite", mp.mpf(6)), ("imag", imag)]
        if real is not None:
            radii.append(("real", real))
        for bound in [x for x in (real, imag) if x is not None]:
            for side in ("0.99999", "1.00001"):
                radii.append(("finite", bound*mp.mpf(side)))
        for branch, r in radii:
            if r:
                wind = full.winding(chi, r)
            else:
                wind = None if chi == star else int(mp.sign(p))
            curve = phase_curve(p, h, kappa, r, wind)
            angles = []
            for angle in DEGREES:
                d = mp.expj(-mp.pi*angle/180)
                if r:
                    f = full.pure_gravity(chi, r*d)[0]/r
                    resp = full.response(0, chi, 0, r*d, 0, 1)["k_res"][0]/r
                else:
                    f = p*d.real+1j*h*d.imag
                    mixed = orientation.response(0, chi, 0, d, 0)["k_res"][0]
                    resp = mixed*(mp.mpf(3)/8)**2
                angles.append([angle, *pair(f), *pair(resp),
                               None if curve is None else float(curve[angle])])
            tests.append(dict(chi=float(chi), critical=chi == star, branch=branch, r=float(r),
                              real=scalar(real), imag=float(imag), wind=wind, angles=angles))
    return tests


def charged_reference(orientation):
    """Find the physical real null and normalize the true k_res columns by SVD."""
    tests = []
    for charge in ("-.99", "-.73", "-.2", "0", ".2", ".85", ".99"):
        for ratio in ("-1", "-.5", "0", ".5", "1"):
            q, rho = mp.mpf(charge), mp.mpf(ratio)
            sstar, chistar, g, e = orientation.node(q, rho)
            matrices = []
            for s in (mp.mpf(0), mp.mpf(".17"), sstar-mp.mpf(".00001"), sstar,
                      sstar+mp.mpf(".00001"), mp.mpf(".94"), mp.mpf(".999")):
                chi = s*mp.sqrt(1-q**2)
                cols = [orientation.response(q, chi, rho, *v)["k_res"] for v in [(1,0), (0,1)]]
                response = mp.matrix([[mp.re(cols[j][i]) for j in range(2)] for i in range(2)])
                singular = mp.svd_r(response, compute_uv=False)
                normal = response/singular[0]
                matrices.append(dict(s=float(s), at_node=s == sstar,
                                     matrix=[float(normal[i,j]) for i in range(2) for j in range(2)],
                                     ratio=float(singular[1]/singular[0])))
            tests.append(dict(q=float(q), rho=float(rho), s=float(sstar), chi=float(chistar),
                              g=float(g), e=float(e), matrices=matrices))
    return tests


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, default=DEFAULT_RELEASE,
                        help="Extracted kerr-newman-love-numbers directory containing flow/")
    parser.add_argument("--browser", action="append", choices=("chrome", "msedge", "chromium"),
                        help="Run against this Playwright browser channel, repeatable")
    parser.add_argument("--screenshots", type=Path, help="Optional screenshot evidence directory")
    args = parser.parse_args()
    node = shutil.which("node")
    if node is None:
        parser.error("Node is required for the Playwright checks")
    kernels = args.release.resolve() / "flow" / "orientation"
    if not all((kernels / name).is_file() for name in ("orientation.py", "full.py")):
        parser.error("Cannot locate the numerical kernels. Supply --release PATH.")
    sys.path.insert(0, str(kernels))
    import full
    import orientation

    mp.dps = 70
    case = {"kerr": kerr_reference(full, orientation), "charged": charged_reference(orientation)}
    print("Python", sys.version.split()[0], "NumPy", np.__version__, flush=True)
    print("Reference precision", mp.dps, "decimal digits", flush=True)
    for source in (kernels / "orientation.py", kernels / "full.py"):
        print(source.name, "SHA256", hashlib.sha256(source.read_bytes()).hexdigest(), flush=True)
    print("HTML SHA256", hashlib.sha256(HTML.read_bytes()).hexdigest(), flush=True)
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    # Node resolves a local Playwright installation or the caller's NODE_PATH.
    for browser in args.browser or ["chrome"]:
        cmd = [node, str(HERE / "qa.cjs"), browser]
        if args.screenshots:
            target = args.screenshots.resolve() / browser
            target.mkdir(parents=True, exist_ok=True)
            cmd.append(str(target))
        subprocess.run(cmd, cwd=HERE, env=env, text=True, input=json.dumps(case, allow_nan=False), check=True)
    print("PASS", flush=True)


if __name__ == "__main__":
    main()
