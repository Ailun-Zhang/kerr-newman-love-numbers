"""How an equatorial octupole differs from its m=1 component."""

from figures import B, R, D, save, plt, np
from matplotlib.patches import Circle
from matplotlib.colors import LinearSegmentedColormap


def plot():
    fig = plt.figure(figsize=(6.78, 2.31))
    ax = fig.add_axes([0.0, 0.015, 0.447, 0.95])
    ax.set_xlim(-0.41, 6.5)
    ax.set_ylim(-1.8, 2.1)
    ax.set_aspect("equal")
    ax.axis("off")
    t = np.linspace(-1, 1, 361)
    X, Y = np.meshgrid(t, t)
    v = X + 1j * Y
    terms = [-15 / 8 * (0.8 - X * X - Y * Y) * X, 5 / 8 * np.real(v**3)]
    tot = 0.5 * (5 * X**3 - 3 * X)
    assert np.max(abs(terms[0] + terms[1] - tot)) < 3.0e-15
    cmap = LinearSegmentedColormap.from_list(
        "sign", ["#b43e10", "#f1a068", "#fffefa", "#86c4de", "#005689"], N=256
    )
    for idx, arr in enumerate([*terms, tot]):
        x = 0.5 + 2.53 * idx
        patch = Circle((x, 0.23), 0.889, ec="#566169", fc="none", lw=0.48, zorder=4)
        ax.add_patch(patch)
        im = ax.imshow(
            arr,
            origin="lower",
            extent=(x - 0.889, x + 0.889, -0.659, 1.119),
            vmin=-1,
            vmax=1,
            cmap=cmap,
            zorder=2,
            interpolation="bilinear",
        )
        im.set_clip_path(patch)
        ax.text(
            x,
            1.516,
            [r"$|m|=1$", r"$|m|=3$", r"$P_3(X^1/r)$"][idx],
            fontsize=8.4,
            ha="center",
            va="center",
        )
        ax.text(
            x,
            -1.08,
            [r"$A_1$", r"$A_3$", r"$A_{\rm tot}$"][idx],
            fontsize=9.1,
            ha="center",
            va="center",
            color=[B, R, D][idx],
        )
    for x, sign in [(1.758, r"$+$"), (4.294, r"$=$")]:
        ax.text(x, 0.23, sign, va="center", ha="center", fontsize=12)
    ax.text(
        3.01,
        -1.65,
        "incident octupole seen along the spin",
        fontsize=7.75,
        ha="center",
        va="center",
    )
    ax = fig.add_axes([0.572, 0.195, 0.408, 0.756])
    chi = np.linspace(0, 1, 501)
    x = chi**2
    a = (179 * x - 56) / 264
    b = 7 * (1 - 25 * x) / 33
    s = -37 * x / 8
    assert np.max(np.abs(a + b - s)) < 1.0e-14
    ax.axhline(0, lw=0.58, color="#7a868e")
    ax.set_yscale("asinh", linear_width=0.105)
    ax.plot(chi, a, color=B, lw=1.22)
    ax.plot(chi, b, color=R, lw=1.19, ls="--")
    ax.plot(chi, s, color=D, lw=1.05)
    ax.set_xlim(0, 1)
    ax.set_ylim(-6, 0.77)
    for xy, clr in [((np.sqrt(56 / 179), 0), B), ((0.2, 0), R), ((0, 0), D)]:
        ax.plot(*xy, "o", ms=3.6, mfc="white", mec=clr, mew=0.9, clip_on=False, zorder=5)
    ax.set_yticks([-5, -1, -0.2, 0, 0.2, 0.6], ["−5", "−1", "−0.2", "0", "0.2", "0.6"])
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1], ["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_xlabel(r"spin $\chi=a/M$", labelpad=2.3)
    ax.set_ylabel(r"$\alpha_{33}^{\parallel}/(M^4\mathcal{E}^2\mathcal{O})$", labelpad=1.5)
    ax.text(0.76, 0.346, r"$A_1$", color=B, ha="center", fontsize=8.7)
    ax.annotate(
        r"$A_3$",
        (0.117, 0.139),
        (0.291, 0.329),
        xycoords="data",
        ha="center",
        color=R,
        fontsize=8.7,
        arrowprops=dict(arrowstyle="-", color=R, lw=0.59),
    )
    ax.annotate(
        r"$A_{\rm tot}$",
        (0.277, -0.357),
        (0.125, -1.34),
        ha="center",
        color=D,
        fontsize=8.7,
        arrowprops=dict(arrowstyle="-", color=D, lw=0.59),
    )
    save(fig, "point_pattern")


if __name__ == "__main__":
    plot()
