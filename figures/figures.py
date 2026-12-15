"""Generate vector figures for the Letter. Physical potentials follow the paper.
Requires numpy, matplotlib. Run from any directory. No network or LaTeX dependency."""

from pathlib import Path
import math, csv, sys
from fractions import Fraction
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Circle, FancyArrowPatch
import numpy as np

BASE = Path(__file__).resolve().parent
DEST = Path(sys.argv[1]) if len(sys.argv) > 1 else BASE
DEST.mkdir(exist_ok=True, parents=True)
mpl.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["STIXGeneral", "Times New Roman"],
        "mathtext.fontset": "stix",
        "font.size": 8.2,
        "axes.labelsize": 9.4,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 8.0,
        "legend.frameon": False,
        "axes.linewidth": 0.65,
        "lines.linewidth": 1.2,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": "#191c20",
        "axes.edgecolor": "#191c20",
        "axes.labelcolor": "#191c20",
        "xtick.color": "#191c20",
        "ytick.color": "#191c20",
        "axes.unicode_minus": True,
    }
)
B = "#0072B2"
R = "#D55E00"
G = "#00846A"
P = "#8F4A88"
D = "#1d2630"
GR = "#656b75"
W = 3.375


def save(fig, name):
    fig.canvas.draw()
    fig.savefig(
        DEST / (name + ".pdf"), metadata={"CreationDate": None, "ModDate": None, "Author": "Alan Zhang"}
    )
    fig.savefig(DEST / (name + ".png"), dpi=320)
    plt.close(fig)


def phase():
    fig = plt.figure(figsize=(W, 1.52))
    ax = fig.add_axes([0.002, 0.002, 0.996, 0.996])
    ax.set_aspect("equal")
    ax.axis("off")
    centers = [0, 2.56, 5.12]
    ax.set_xlim(-1.28, 6.4)
    ax.set_ylim(-1.78, 1.68)
    for i, (x, lab, formula, delta) in enumerate(
        zip(
            centers,
            ["Applied tide", "Linear response", "Logarithmic slope"],
            [r"$\cos 2\phi$", r"$\sin 2\phi$", r"$\cos 2\phi$"],
            [0, np.pi / 4, 0],
        )
    ):
        ax.add_patch(Circle((x, 0), 1, ec="#c6cdd3", lw=0.45, fc="#fbfcfd"))
        for j in range(4):
            phi = np.linspace(-np.pi / 4, np.pi / 4, 161)
            rr = np.maximum(np.cos(2 * phi), 0)
            ang = phi + delta + j * np.pi / 2
            ax.fill(
                x + rr * np.cos(ang),
                rr * np.sin(ang),
                fc="#86c7e3" if j % 2 == 0 else "#fff1de",
                ec=B if j % 2 == 0 else R,
                lw=0.9,
                joinstyle="round",
            )
            a = delta + j * np.pi / 2
            ax.text(
                x + 0.651 * np.cos(a),
                0.651 * np.sin(a) + 0.01,
                "+" if j % 2 == 0 else "−",
                ha="center",
                va="center",
                color="#004c71" if j % 2 == 0 else "#a63d09",
                fontsize=8.8,
            )
        ax.add_patch(Circle((x, 0), 0.079, fc=D, ec="white", lw=0.5))
        ax.text(x, 1.36, lab, fontsize=8.05, va="center", ha="center")
        ax.text(x, -1.385, formula, ha="center", va="center", fontsize=8.7)
    ax.text(1.28, 0, r"$\to$", ha="center", va="center", fontsize=10, color=GR)
    ax.text(3.84, 0, r"$\to$", ha="center", va="center", fontsize=10, color=GR)
    save(fig, "phase")


def h(l):
    f = math.factorial
    return 4**l * f(l + 2) * f(l - 2) * f(l) ** 2 / (f(2 * l + 1) * f(2 * l))


def slope(chi, l, q=0.6, ratio=1.4):
    # coefficient of r^{-l-1} log(r/R) divided by g0 M^{2l+3}, unit G_LL.
    p = (l - 1) / (l + 2)
    product = np.prod([(1 - q * q - chi**2) + (l * chi / j) ** 2 for j in range(1, l)], axis=0)
    return 4 * l * l * chi * h(l) * (1 + p * q**2) * (2 * chi - ratio) * product


def lock():
    fig = plt.figure(figsize=(W, 2.45))
    ax = fig.add_axes([0.146, 0.188, 0.819, 0.784])
    chi = np.linspace(0, 0.8, 1401)
    ax.set(xlim=(0, 0.801), ylim=(-3.18, 7.13))
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.7, 0.8], ["0", "0.2", "0.4", "0.6", "0.7", "0.8"])
    ax.set_yticks([-2, 0, 2, 4, 6])
    ax.set_xlabel(r"spin $\chi=a/M$", labelpad=2)
    ax.set_ylabel(r"$\mathrm{Re}\,\mathcal{B}_{\ell\ell}^{gg}\,/\,(g_0 M^{2\ell+3})$", labelpad=2.5)
    ax.axhline(0, lw=0.6, color="#8d979f", zorder=0)
    ax.axvline(0.7, lw=0.65, ls=(0, (2.3, 2.4)), color="#87929d", zorder=0)
    for l, col, dash in [
        (2, B, "-"),
        (3, R, (0, (4, 1.55))),
        (4, G, (0, (1.5, 1.2))),
        (5, P, (0, (5, 1, 1, 1))),
    ]:
        val = slope(chi, l)
        ax.plot(chi, val, color=col, ls=dash, lw=1.25, label=rf"$\ell={l}$")
        assert abs(slope(0.7, l)) < 1.0e-14
    ax.plot(0.7, 0, "o", color="white", mec=D, ms=4.0, mew=0.86, zorder=7)
    ax.legend(
        ncol=1,
        bbox_to_anchor=(0.010, 1.01),
        loc="upper left",
        labelspacing=0.22,
        borderaxespad=0.18,
        handlelength=2.1,
        handletextpad=0.48,
    )
    ax.annotate(
        r"$\Omega_{\rm p}=\delta\Omega_\ast$",
        xy=(0.694, 0.18),
        xytext=(0.49, 2.55),
        ha="center",
        va="center",
        fontsize=8.8,
        arrowprops={"arrowstyle": "->", "color": D, "lw": 0.6, "shrinkB": 2.4, "shrinkA": 0.4},
    )
    save(fig, "locking")


def bet(q, a=0.5):
    fac = (
        12
        * a
        / 1365
        * 1024
        / 1486485
        * np.prod([(1 - q * q - a * a) + (6 * a / j) ** 2 for j in range(1, 6)], axis=0)
    )
    return np.array([q * (1142 * q * q - 115), 672 * q**4 + 430 * q * q - 75]) * fac


def reversal():
    fig = plt.figure(figsize=(W, 2.42))
    ax = fig.add_axes([0.169, 0.19, 0.807, 0.779])
    q = np.linspace(0, 0.625, 901)
    zero1 = np.sqrt(115 / 1142)
    zero2 = np.sqrt((np.sqrt(386500) - 430) / 1344)
    assert abs(bet(zero1)[0]) < 1e-14 and abs(bet(zero2)[1]) < 1e-14
    ax.axvspan(zero1, zero2, color="#e7eef0", zorder=0)
    ax.axhline(0, color="#8d979f", lw=0.6, zorder=1)
    ax.set(xlim=(0, 0.625), ylim=(-18.9, 16.6))
    ax.set_xticks(np.arange(0, 0.61, 0.1), ["0", "0.1", "0.2", "0.3", "0.4", "0.5", "0.6"])
    ax.set_yticks([-15, -10, -5, 0, 5, 10, 15])
    ax.set_xlabel(r"charge $Q/M$", labelpad=2)
    ax.set_ylabel(r"$10^{3}\,\mathrm{Im}\,\beta_{66}\,/\,M^{15}$", labelpad=1.8)
    with open(BASE / "direct_cubic.csv", encoding="utf8") as fin:
        z = np.array([[float(Fraction(v)) for v in row] for row in list(csv.reader(fin))[1:]])
    np.testing.assert_allclose(z[:, 2:].T, bet(z[:, 0]), atol=2e-16, rtol=1e-12)
    for k, (label, col, dash, mark) in enumerate(
        [("gravitational", B, "-", "o"), ("electric", R, (0, (4, 1.8)), "s")]
    ):
        ax.plot(q, bet(q)[k] * 1000, color=col, lw=1.23, ls=dash)
        ax.plot(
            z[:-1, 0],
            z[:-1, k + 2] * 1000,
            ls="none",
            marker=mark,
            ms=3.45,
            mfc="white",
            mec=col,
            mew=0.97,
            zorder=5,
        )
        ax.plot(
            z[-1, 0],
            z[-1, k + 2] * 1000,
            ls="none",
            marker=mark,
            ms=2.05,
            mfc="white",
            mec=col,
            mew=0.97,
            zorder=5,
        )
    ax.annotate(
        "gravitational",
        xy=(0.155, -2.84),
        xytext=(0.134, 5.55),
        ha="center",
        va="bottom",
        fontsize=8.0,
        color=B,
        arrowprops={"arrowstyle": "-", "lw": 0.57, "color": B, "shrinkB": 2.0},
    )
    ax.annotate(
        "electric",
        xy=(0.265, -7.8),
        xytext=(0.455, -12.6),
        ha="center",
        va="center",
        fontsize=8.0,
        color=R,
        arrowprops={"arrowstyle": "-", "lw": 0.57, "color": R, "shrinkB": 1.7},
    )
    save(fig, "reversals")


if __name__ == "__main__":
    phase()
    lock()
    reversal()
