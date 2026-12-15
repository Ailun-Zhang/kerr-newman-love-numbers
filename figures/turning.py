"""The m=3 sky, orientation of the complex coefficient and the charge threshold."""

import csv
from fractions import Fraction
from figures import B, G, R, D, BASE, save, plt, np, sys, math
from matplotlib.patches import Circle, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap
from mpmath import mp

sys.path.insert(0, str(BASE.parent / "flow" / "orientation"))
from orientation import blocks, det
from full import winding

alpha0 = math.sqrt(56 / 179)
dark = "#22262a"
slate = "#5b6571"
warm, cool, mint = "#fce7db", "#dfedf7", "#e0f2ea"
navy = "#185c87"
cmap = LinearSegmentedColormap.from_list(
    "sign", ["#ba3909", "#f4a56a", "#fffefa", "#8bc5df", "#005588"], N=256
)
mp.dps = 42


def fco(chi, radius, psi):
    y = chi**2
    k = 896 / 325 * (1 - 3 * y / 4) * (1 + 248 * y / 7)
    z = radius * np.exp(-1j * psi)
    return (56 - 179 * y) * z.real + 1j * (28 + 707 * y) * z.imag + k * z**3


def arrow(ax, a, b, color=D, lw=0.76, size=5, curve=0.0, zorder=8):
    ax.add_patch(
        FancyArrowPatch(
            a,
            b,
            arrowstyle="-|>",
            shrinkA=0,
            shrinkB=0,
            mutation_scale=size,
            connectionstyle=f"arc3,rad={curve}",
            fc=color,
            ec=color,
            lw=lw,
            zorder=zorder,
            clip_on=False,
        )
    )


def sky(ax, x, y, r, n, coeff):
    # Orthographic northern hemisphere. X+iY = sin(theta) exp(i phi).
    p = np.linspace(-1, 1, 261)
    xx, yy = np.meshgrid(p, p)
    u = xx + 1j * yy
    a = u * (0.8 - xx * xx - yy * yy) if n == 1 else u**3
    peak = (1.6 / 3) * math.sqrt(0.8 / 3) if n == 1 else 1
    val = (a * coeff).real / (abs(coeff) * peak)
    patch = Circle((x, y), r, fc="none", ec=slate, lw=0.46, zorder=3)
    ax.add_patch(patch)
    im = ax.imshow(
        val,
        origin="lower",
        cmap=cmap,
        interpolation="bilinear",
        extent=(x - r, x + r, y - r, y + r),
        vmin=-1,
        vmax=1,
        zorder=2,
    )
    im.set_clip_path(patch)
    if n == 1:
        ax.add_patch(
            Circle(
                (x, y), math.sqrt(0.8) * r, fc="none", ec="#6d777f", lw=0.35, alpha=0.62, zorder=4
            )
        )
    # A marker picks one continuous positive maximum.
    return r * (math.sqrt(0.8 / 3) if n == 1 else 0.88)


def snapshots(ax, radius=0.35):
    ax.set_xlim(-1.93, 6.87)
    ax.set_ylim(-1.33, 5.56)
    ax.set_aspect("equal")
    ax.axis("off")
    for col, psi in enumerate([0, np.pi / 2, np.pi]):
        x = 0.98 + col * 2.345
        ax.text(
            x,
            5.26,
            [r"$\psi=0^\circ$", r"$90^\circ$", r"$180^\circ$"][col],
            ha="center",
            va="center",
            fontsize=8.8,
        )
        for row, chi in enumerate([None, 0.3, 0.8]):
            y = 3.99 - row * 2.075
            phi = psi if row == 0 else (psi if row == 1 else np.pi - psi) / 3
            z = np.exp(-1j * psi) if row == 0 else fco(chi, radius, psi)
            assert (np.exp(1j * (1 if row == 0 else 3) * phi) * z).real > 0
            rp = sky(ax, x, y, 0.872, 1 if row == 0 else 3, z)
            if row and col != 2:
                # The marked positive maximum moves by 30 degrees in opposite senses.
                direct = 1 if row == 1 else -1
                phi1 = phi + direct * math.radians(5)
                phi2 = phi + direct * math.radians(32)
                rr = 0.66
                arrow(
                    ax,
                    (x + rr * math.cos(phi1), y + rr * math.sin(phi1)),
                    (x + rr * math.cos(phi2), y + rr * math.sin(phi2)),
                    D,
                    lw=0.65,
                    size=4.2,
                    curve=-0.135 * direct,
                    zorder=7,
                )
            rx = x + rp * math.cos(phi)
            ry = y + rp * math.sin(phi)
            ax.plot(
                rx,
                ry,
                marker="o",
                ms=3.15,
                markeredgecolor="white",
                mew=0.45,
                mfc="#151a1f",
                zorder=6,
            )
            if not col:
                line1 = ["Applied", "Response", "Response"][row]
                line2 = [r"$m=1$", r"$\chi=0.30$", r"$\chi=0.80$"][row]
                ax.text(-0.18, y + 0.25, line1, ha="right", va="center", fontsize=8.2)
                ax.text(
                    -0.18,
                    y - 0.25,
                    line2,
                    ha="right",
                    va="center",
                    color=[dark, B, R][row],
                    fontsize=8.4,
                )
            if col < 2:
                arrow(ax, (x + 1.008, y), (x + 1.35, y), slate, lw=0.6, size=4.2)


def panel_map(ax, small=False):
    x = np.linspace(0, 1, 1501)
    y = x * x
    h = 28 + 707 * y
    k = 896 / 325 * (1 - 3 * y / 4) * (1 + 248 * y / 7)
    hi = np.sqrt(h / k)
    xp = np.linspace(alpha0, 1, 1001)
    kp = 896 / 325 * (1 - 3 * xp * xp / 4) * (1 + 248 * xp * xp / 7)
    lo = np.sqrt(np.maximum(0, 179 * xp * xp - 56) / kp)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 5.95)
    ax.fill_between(x, 0, hi, facecolor=cool, linewidth=0)
    ax.fill_between(x, hi, 6, facecolor=mint, linewidth=0)
    ax.fill_between(xp, 0, lo, facecolor=warm, linewidth=0)
    ax.plot(x, hi, color=G, lw=1.37)
    ax.plot(xp, lo, color=R, lw=1.37)
    ax.plot([alpha0], [0], "o", ms=3.85, mec=R, mfc="white", mew=1, zorder=8, clip_on=False)
    ax.set_xlabel(r"spin $\chi=a/M$", labelpad=2.3)
    ax.set_ylabel(r"amplitude ratio $M|Z_g|/\mathcal{E}$", labelpad=2.65)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1], ["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_yticks(np.arange(0, 6))
    # W counts full turns of the output Fourier amplitude per input turn.
    for xx, yy, n, col in [(0.38, 4.72, 3, G), (0.245, 1.59, 1, B), (0.903, 0.46, -1, R)]:
        assert winding(mp.mpf(xx), mp.mpf(yy)) == n
        ax.text(
            xx,
            yy,
            r"$W=" + ("+" if n > 0 else "") + str(n) + "$",
            color=col,
            ha="center",
            va="center",
            fontsize=9.3,
        )
    ax.annotate(
        r"$\chi_* = 0.5593$",
        (alpha0, 0),
        (0.443, 0.83),
        ha="center",
        va="center",
        fontsize=8.05,
        arrowprops={"arrowstyle": "-", "lw": 0.59, "color": D, "shrinkB": 3, "shrinkA": 1},
    )
    ax.text(0.29, 3.21, r"$\mathrm{Re}\,Z_g=0$", ha="center", va="center", fontsize=7.95, color=G)
    ax.text(
        0.756,
        1.67,
        r"$\mathrm{Im}\,Z_g=0$",
        ha="center",
        va="center",
        fontsize=7.95,
        color="#ab410e",
        rotation=16,
    )
    if not small:
        for chi in [0.3, 0.8]:
            ax.plot([chi], [0.35], marker="o", ms=4.4, mfc=dark, mec="white", mew=0.55, zorder=6)


def kerr():
    fig = plt.figure(figsize=(6.9, 2.55))
    ax = fig.add_axes([0.002, 0.017, 0.462, 0.96])
    snapshots(ax)
    ax = fig.add_axes([0.546, 0.186, 0.436, 0.775])
    panel_map(ax)
    save(fig, "turning")
    fig = plt.figure(figsize=(3.375, 2.45))
    ax = fig.add_axes([0.153, 0.19, 0.82, 0.779])
    panel_map(ax, True)
    save(fig, "finite")


def crit(q, rho):
    w = (rho - q) / (1 - rho * q)
    c = det(blocks(q, w, 0)[0])
    p = det(blocks(q, w, 1)[0])
    m = det(blocks(q, w, -1)[0])
    f, h = (p + m) / 2 - c, (p - m) / 2
    x = (-h - np.sqrt(h * h - 4 * f * c)) / (2 * f)
    assert np.all(x > 0) and np.all(x < 1)
    return np.sqrt(x)


def vals():
    with (BASE.parent / "flow" / "physical" / "kn_4d_points.csv").open(
        newline="", encoding="utf8"
    ) as fp:
        data = list(csv.DictReader(fp))
    for row in data:
        q, rho = map(lambda s: float(Fraction(s)), (row["q"], row["rho2"]))
        assert abs(crit(q, rho) - float(row["s"])) < 3.0e-14
        yield q, rho, float(row["s"])


def critical():
    fig = plt.figure(figsize=(3.365, 2.26))
    ax = fig.add_axes([0.154, 0.202, 0.811, 0.748])
    grid = np.linspace(0, 1, 900)
    data = list(vals())
    for rho, kind, c, ls in [(-0.5, "s", R, "--"), (0.5, "^", G, "-."), (0, "o", B, "-")]:
        v = crit(grid, rho)
        ax.plot(grid, v, ls, color=c, lw=1.24)
        sampled = [(q, s) for q, r, s in data if r == rho]
        ax.plot(*zip(*sampled), kind, ms=3.1, mfc="white", mec=c, mew=0.76, zorder=4, clip_on=False)
    ax.set_xlim(0, 1)
    ax.set_ylim(0.505, 0.974)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1], ["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_yticks([0.55, 0.65, 0.75, 0.85, 0.95])
    ax.set_xlabel(r"charge $q=Q/M$", labelpad=2.3)
    ax.set_ylabel(r"critical spin fraction $s_*$", labelpad=2.7)
    for rho, pos, x, lab, c in [
        (-0.5, (0.234, 0.81), 0.372, r"$\rho_2=-1/2$", R),
        (0, (0.536, 0.718), 0.601, r"$\rho_2=0$", B),
        (0.5, (0.71, 0.533), 0.696, r"$\rho_2=1/2$", G),
    ]:
        ax.annotate(
            lab,
            (x, crit(x, rho)),
            pos,
            ha="center",
            va="center",
            color=c,
            fontsize=8.55,
            arrowprops={"arrowstyle": "-", "lw": 0.6, "color": c, "shrinkA": 1, "shrinkB": 2.7},
        )
    save(fig, "threshold")


if __name__ == "__main__":
    kerr()
    critical()
