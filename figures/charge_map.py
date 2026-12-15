"""Charged-horizon figure: the blind direction of the mixed octupole response.

Run:  python -B figures/charge_map.py generated
Writes charge_map.pdf and charge_map.png, no LaTeX, no network.

Design
  (a) What happens at one charge.  The real response sends the unit circle of
      applied (mass, electric) octupoles to an ellipse.  The ellipse closes to a
      segment at s*, and reopens with the opposite orientation.
  (b) Where it happens and which mixture is lost, for every charge and tide.
      Tone is s*.  A headless rod is the blind mixture: a projective direction,
      so it has no arrow and the pole of the ratio Z_e/Z_g never appears.
"""

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "flow" / "orientation"))

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Polygon
from matplotlib.patheffects import withStroke

import orientation

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["STIXGeneral"],
        "mathtext.fontset": "stix",
        "font.size": 8.5,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 2.8,
        "ytick.major.size": 2.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

INK = "#1a1a1a"
GREY = "#6b6b6b"
LINE = "#3d6f99"
SAMPLE = (0.2, 0.5)  # (Q/M, rho_2) shown in panel (a)
BLIND = "#b5330a"  # the blind mixture, everywhere
TONE = LinearSegmentedColormap.from_list(
    "spin", ["#ffffff", "#dfeaf3", "#b4cfe3", "#83adce", "#5c8db8"]
)


# ---------------------------------------------------------------- kernel
def response(q, rho, x):
    """Physical real block: rows (mass, electric) output, columns input.

    q, rho, x broadcast; result has shape (..., 2, 2).  The positive factor
    (1-q rho)^2 b^2 of the overall growth is left out: it moves no zero.
    """
    q, rho, x = np.broadcast_arrays(*(np.asarray(v, float) for v in (q, rho, x)))
    w = (rho - q) / (1.0 - q * rho)
    seed = np.array(orientation.blocks(q, w, x)[0])  # (2, 2, ...)
    seed = np.moveaxis(seed, (0, 1), (-2, -1))
    one = np.ones_like(q)
    up = np.stack([np.stack([one, q], -1), np.stack([q, one], -1)], -2)
    down = np.stack([np.stack([one, -q], -1), np.stack([-q, one], -1)], -2)
    # The electric and mass propagation coefficients have opposite signs.
    # h_31/h_32 = -2/5. Dropping the *common* positive transfer rescales
    # the images, without changing the two ellipse axes relative to each other.
    return 8 / 31185 * up @ np.diag([1.0, -0.4]) @ seed @ down / (1.0 - q * q)[..., None, None]


def threshold(q, rho):
    """s*(q, rho): the one zero in (0,1) of a determinant quadratic in s^2."""
    q, rho = np.broadcast_arrays(np.asarray(q, float), np.asarray(rho, float))
    w = (rho - q) / (1.0 - q * rho)
    # the two boosts only multiply the determinant by a positive constant
    d0, dh, d1 = (orientation.det(orientation.blocks(q, w, x)[0]) for x in (0.0, 0.5, 1.0))
    if not (np.all(d0 > 0) and np.all(d1 < 0)):
        raise ArithmeticError("Missing sign change.")
    a = 2.0 * (d0 + d1 - 2.0 * dh)
    b = d1 - d0 - a
    # positive d0, negative d1: the zero in (0,1) is this branch for either sign of a
    return np.sqrt(2.0 * d0 / (-b + np.sqrt(b * b - 4.0 * a * d0)))


def blind(q, rho):
    """Angle in [0, pi) of the applied (mass, electric) octupole that is lost."""
    v = np.linalg.svd(response(q, rho, threshold(q, rho) ** 2))[2][..., -1, :]
    return np.arctan2(v[..., 1], v[..., 0]) % np.pi


# ---------------------------------------------------------------- artwork
def draw_collapse(ax, q, rho, spins_below, spin_above):
    """Ellipses at their true positions on an s axis, in inches."""
    s0, ang = float(threshold(q, rho)), float(blind(q, rho))
    if ang > np.pi / 2:
        ang -= np.pi
    b = np.array([np.cos(ang), np.sin(ang)])
    t = np.linspace(0, 2 * np.pi, 361)
    ring = np.array([np.cos(t), np.sin(t)])
    rad, yc, x0, length = 0.27, 0.70, 1.03, 2.12
    small = dict(ha="center", va="baseline", fontsize=8)

    # input: the unit circle of applied mixtures
    c = np.array([0.47, yc])
    ax.text(c[0], 1.07, "applied", **small)
    ax.text(c[0], yc - rad - 0.13, "mass", fontsize=7.5, ha="center", va="baseline", color=GREY)
    ax.text(
        c[0] - rad - 0.05,
        yc,
        "electric",
        fontsize=7.5,
        ha="right",
        va="center",
        color=GREY,
        rotation=90,
    )
    ax.annotate(
        "",
        (1.0, yc),
        (0.79, yc),
        arrowprops=dict(
            arrowstyle="-|>,head_width=0.13,head_length=0.26",
            color=INK,
            lw=0.7,
            shrinkA=0,
            shrinkB=0,
        ),
    )
    ax.add_patch(Circle(c, rad, fc="white", ec=INK, lw=0.8))
    for d in ((1, 0), (0, 1)):
        e = np.outer((-rad, rad), d) + c
        ax.plot(*e.T, color="#bdbdbd", lw=0.5, zorder=1)
    seg = np.outer((-rad, rad), b) + c
    ax.plot(*seg.T, color=BLIND, lw=1.8, solid_capstyle="round")
    ax.plot(*seg[1], "o", ms=3.6, color=BLIND)

    for s in (*spins_below, s0, spin_above):
        M = response(q, rho, s * s)
        M = M / np.linalg.svd(M)[1][0] * rad
        c = np.array([x0 + length * s, yc])
        pts = (M @ ring).T + c
        face = "#b4cfe3" if s < s0 - 1e-9 else "white"
        ax.add_patch(
            Polygon(pts, closed=True, fc=face, ec=INK, lw=0.8, joinstyle="round", hatch=None)
        )
        tip = M @ b
        seg = np.array([-tip, tip]) + c
        ax.plot(*seg.T, color=BLIND, lw=1.8, solid_capstyle="round")
        ax.plot(*seg[1], "o", ms=3.6, color=BLIND)
    base = 0.30
    ax.plot([x0, x0 + length], [base, base], color=INK, lw=0.6)
    for s, lab in ((0, "0"), (s0, rf"$s_{{\!\ast}}={s0:.3f}$"), (1, "1")):
        ax.plot([x0 + length * s] * 2, [base, base + 0.04], color=INK, lw=0.6)
        ax.text(x0 + length * s, base - 0.14, lab, color=BLIND if s == s0 else INK, **small)
    ax.text(x0 + length * 0.214, base - 0.14, r"$s=a/b$", **small)
    for s, lab in (
        (sum(spins_below) / len(spins_below), "induced"),
        (s0, "collapsed"),
        (spin_above, "reversed"),
    ):
        ax.text(x0 + length * s, 1.07, lab, **small)
    return s0


def draw_map(ax, cax):
    edge = np.linspace(-1, 1, 801, endpoint=False) + 1 / 801
    Q, P = np.meshgrid(edge, edge)
    S = threshold(Q, P)
    im = ax.imshow(
        S,
        origin="lower",
        extent=(-1, 1, -1, 1),
        cmap=TONE,
        vmin=0.55,
        vmax=0.95,
        interpolation="bilinear",
    )
    levels = [0.6, 0.7, 0.8, 0.9]
    ax.contour(Q, P, S, levels=levels, colors=LINE, linewidths=0.6)
    g = np.arange(-5, 6) / 6  # vertical grid includes the example
    q, p = (v.ravel() for v in np.meshgrid(np.arange(-4, 5) / 5, g))
    A, h = blind(q, p), 0.056
    d = h * np.stack([np.cos(A), np.sin(A)], -1)
    o = np.stack([q, p], -1)
    rods = LineCollection(
        np.stack([o - d, o + d], 1), colors=BLIND, linewidths=1.25, capstyle="round"
    )
    rods.set_path_effects([withStroke(linewidth=2.4, foreground="white")])
    ax.add_collection(rods)

    # capsules: neutral hole with a pure mass tide, and the case opened up in (a)
    for point in ((0.0, 0.0), SAMPLE):
        A = float(blind(*point))
        e = np.outer((-h, h), (np.cos(A), np.sin(A))) + point
        for lw, color in ((5.2, INK), (3.8, "white"), (1.5, BLIND)):
            ax.plot(*e.T, color=color, lw=lw, solid_capstyle="round", zorder=5)
    halo = [withStroke(linewidth=2.2, foreground="white")]
    ax.text(
        0.0,
        0.085,
        rf"$s_*= {float(threshold(0, 0)):.3f}$",
        fontsize=8,
        ha="center",
        va="center",
        path_effects=halo,
        zorder=6,
    )
    ax.text(
        SAMPLE[0] + 0.08,
        SAMPLE[1] + 0.087,
        rf"(a) $ {np.tan(float(blind(*SAMPLE))):.3f}$",
        fontsize=8,
        ha="center",
        va="center",
        path_effects=halo,
        zorder=6,
    )

    cb = plt.colorbar(im, cax=cax, ticks=levels)
    cb.outline.set_linewidth(0.6)
    cb.ax.hlines(levels, 0, 1, color=LINE, lw=0.6)
    return cb


def main():
    W, H = 3.375, 4.22
    fig = plt.figure(figsize=(W, H))
    top = fig.add_axes([0, 1 - 1.2 / H, 1, 1.2 / H])
    top.set(xlim=(0, W), ylim=(0, 1.2))
    top.axis("off")
    top.text(0.03, 1.07, "(a)", fontsize=9, va="baseline")
    draw_collapse(top, *SAMPLE, (0.17,), 0.94)

    side, left, low = 2.36, 0.50, 0.40
    ax = fig.add_axes([left / W, low / H, side / W, side / H])
    cax = fig.add_axes([2.94 / W, low / H, 0.09 / W, side / H])
    draw_map(ax, cax)
    head = (low + side + 0.07) / H
    fig.text(0.03 / W, head, "(b)", fontsize=9, va="baseline")
    fig.text(3.31 / W, head, r"spin fraction $s_{\!\ast}$", fontsize=8.5, ha="right", va="baseline")
    fig.add_artist(
        plt.Line2D(
            [left / W, (left + 0.14) / W],
            [head + 0.03 / H] * 2,
            color=BLIND,
            lw=1.25,
            solid_capstyle="round",
        )
    )
    fig.text(
        (left + 0.20) / W, head, r"octupole slope $Z_e/Z_g$", fontsize=8.5, va="baseline", color=BLIND
    )
    ax.set_xlabel(r"charge $Q/M$", labelpad=2)
    ax.set_ylabel(r"tide ratio $\rho_2=V_2/U_2$", labelpad=0)
    ax.set_xticks([-1, -0.5, 0, 0.5, 1], ["$-1$", "$-0.5$", "0", "0.5", "1"])
    ax.set_yticks([-1, -0.5, 0, 0.5, 1], ["$-1$", "$-0.5$", "0", "0.5", "1"])
    dest = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    dest.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        dest / "charge_map.pdf",
        metadata={"CreationDate": None, "ModDate": None, "Author": "Alan Zhang"},
    )
    fig.savefig(dest / "charge_map.png", dpi=600, metadata={"Software": None})


if __name__ == "__main__":
    main()
