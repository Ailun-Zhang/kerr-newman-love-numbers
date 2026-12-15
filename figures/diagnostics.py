"""Direct comparison of tidal orders and the rapid-rotation regime."""

from figures import D, R, G, B, BASE, save, plt, np, sys
from matplotlib.patches import FancyArrowPatch

sys.path.insert(0, str(BASE.parent / "work" / "ordering"))
from order import coefficients, pieces


def place(ax, x, y, s, x0, y0, col):
    ax.annotate(
        s,
        (x, y),
        (x0, y0),
        ha="center",
        va="center",
        fontsize=8.5,
        color=col,
        arrowprops=dict(arrowstyle="-", lw=0.56, color=col, shrinkA=1, shrinkB=2),
    )


def compare():
    """Plot k/k0 on an asinh axis to retain each sign."""
    chi = np.linspace(0, 1, 1201)
    x = chi**2

    def transfer(m):
        f = np.ones_like(x)
        f[1:-1] = np.pi * m * chi[1:-1] / np.tanh(np.pi * m * chi[1:-1] / np.sqrt(1 - x[1:-1]))
        f[-1] = np.pi * m
        for j in range(1, m):
            f *= 1 + ((m / j) ** 2 - 1) * x
        return f

    fig = plt.figure(figsize=(3.375, 2.28))
    ax = fig.add_axes([0.212, 0.185, 0.756, 0.773])
    ax.axhline(0, lw=0.59, color="#777d82")
    curves = (
        (transfer(6) * (1 - 731621 * x / 8841), B, "-", r"$22,22,62$"),
        (transfer(6) * (1 + 2921 * x / 462), G, "--", r"$22,42,42$"),
        (transfer(3) * (1 + 100 * x / 288 - 4553 * x**2 / 288), R, "-.", r"electric $31^3$"),
    )
    ax.set_yscale("asinh", linear_width=1)
    for v, col, ls, lab in curves:
        ax.plot(chi, v, ls=ls, color=col, lw=1.15, label=lab)
        ax.plot(1, v[-1], "o", mfc="white", mec=col, mew=0.82, ms=3, clip_on=False)
    ax.set(ylim=(-3.0e7, 2.0e6), xlim=(0, 1))
    ax.set_yticks(
        [-1.0e6, -1.0e4, -100, -1, 1, 100, 1.0e4, 1.0e6],
        [r"$-10^6$", r"$-10^4$", r"$-10^2$", "−1", "1", r"$10^2$", r"$10^4$", r"$10^6$"],
    )
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1], ["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_xlabel(r"spin $\chi=a/M$", labelpad=2)
    ax.set_ylabel(r"$k_{\rm res}/k_0$", labelpad=1)
    for root in (np.sqrt(8841 / 731621), np.sqrt((50 + 2 * np.sqrt(328441)) / 4553)):
        ax.plot(root, 0, "o", mfc="white", mec=D, mew=0.87, ms=3.4, zorder=4)
    place(ax, 0.318, np.interp(0.318, chi, curves[1][0]), curves[1][-1], 0.218, 1.25e5, G)
    place(ax, 0.704, np.interp(0.704, chi, curves[0][0]), curves[0][-1], 0.37, -2.7e5, B)
    place(ax, 0.763, np.interp(0.763, chi, curves[2][0]), curves[2][-1], 0.772, -8, R)
    save(fig, "spin_range")


def swap():
    fig = plt.figure(figsize=(6.9, 2.29))
    ax = fig.add_axes([0.066, 0.193, 0.301, 0.753])
    v = np.linspace(0, 1, 400)
    ax.fill_between(v, v, v ** (4 / 3), color="#e2ecf0", lw=0)
    for power, cl, ls, u in [(1, B, "-", 0.32), (4 / 3, R, "--", 0.60)]:
        ax.plot(v, v**power, ls=ls, color=cl, lw=1.17)
        a, b = u - 0.045, u + 0.045
        ax.add_patch(
            FancyArrowPatch(
                (a, a**power),
                (b, b**power),
                arrowstyle="-|>",
                fc=cl,
                ec=cl,
                mutation_scale=7,
                lw=0.92,
                zorder=6,
            )
        )
    ax.plot([0, 1], [0, 1], "o", mec=D, mfc="white", mew=0.84, ms=4.2, clip_on=False, zorder=6)
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_xlabel("quadrupole fraction", labelpad=2)
    ax.set_ylabel("octupole fraction", labelpad=2)
    ax.text(0.18, 0.925, "(a)", ha="center", va="center", fontsize=8.5)
    ax.text(0.36, 0.70, "fixed ratio", color=B, fontsize=8.3, ha="center", rotation=39.7)
    ax.text(0.68, 0.22, "vary distance", color=R, fontsize=8.3, ha="center", rotation=44)
    ax2 = fig.add_axes([0.519, 0.193, 0.46, 0.753])
    x = np.linspace(0, 1, 2001)
    y = x * x
    b, h = pieces(y)
    t = np.ones_like(x)
    t[:-1] = np.tanh(np.pi * x[:-1] / np.sqrt(1 - y[:-1])) ** 2
    c2 = (1 + t) * (b + h) / (4 * b)
    c3 = (1 + 3 * t) * h / ((3 + t) * b)
    ax2.axhline(0, color="#747c83", lw=0.52)
    ax2.axhline(1, color=G, lw=1.13)
    ax2.plot(x, c2, "--", color=B, lw=1.23)
    ax2.plot(x, c3, "-", color=R, lw=1.19)
    ix = np.array([218, 842, 1236, 1543, 1950])
    for k in ix:
        row = coefficients(str(x[k]))
        assert abs(float(row["C2"] / row["C1"]) - c2[k]) < 1.0e-12
        assert abs(float(row["C3"] / row["C1"]) - c3[k]) < 1.0e-12
    for v in [
        np.sqrt(14 / 443),
        np.sqrt((5557 + np.sqrt(5557**2 + 4 * 31557 * 252)) / (2 * 31557)),
    ]:
        ax2.plot(v, 0, "o", mfc="white", mec=D, mew=0.85, ms=3.8, zorder=6)
    ax2.set(xlim=(0, 1), ylim=(-7.7, 2.02))
    ax2.set_yticks([-7, -5, -3, -1, 0, 1])
    ax2.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1], ["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax2.set_xlabel(r"spin $\chi=a/M$", labelpad=2)
    ax2.set_ylabel(r"ordered response $D_j/D_1$", labelpad=1.7)
    ax2.text(0.06, 1.59, "(b)", ha="center", va="center", fontsize=8.5)
    ax2.text(0.7, 1.58, r"test $31$", color=G, fontsize=8.5, ha="center")
    place(ax2, 0.72, np.interp(0.72, x, c2), r"test $22$", 0.85, -0.43, B)
    place(ax2, 0.54, np.interp(0.54, x, c3), r"test $33$", 0.365, -2.8, R)
    save(fig, "orders")


if __name__ == "__main__":
    compare()
    swap()
