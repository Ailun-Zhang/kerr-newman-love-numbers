"""The three simultaneous zeros and the charged electric-response curves."""

from figures import B, G, R, D, W, BASE, save, plt, np, sys, math
from mpmath import mp

sys.path.insert(0, str(BASE.parent / "flow" / "octupole"))
from octupole import branches, electric_node, response

mp.dps = 41
grey = "#89949B"
q0, c0 = map(float, electric_node())
s0 = c0 / math.sqrt(1 - q0 * q0)


def callout(ax, point, text, place, color, size=8.45, ha="center", marker=False):
    if marker:
        ax.plot(*point, "o", ms=4.05, mec=D, mew=0.72, mfc=D, zorder=9)
    ax.annotate(
        text,
        xy=point,
        xytext=place,
        ha=ha,
        va="center",
        color=color,
        fontsize=size,
        arrowprops=dict(
            arrowstyle="-", lw=0.54, color=color, shrinkA=1.9, shrinkB=2.35 if marker else 1.05
        ),
    )


def matched():
    qs = np.linspace(0, 1, 281)
    rows = {i: [] for i in (-1, 0, 1)}
    for q in qs:
        a = mp.mpf(str(q)) if q < 1 else mp.mpf(1) - mp.mpf("1e-19")
        values = branches(a)
        for j, entry in values.items():
            w, r, s, chi = entry
            rows[j].append((float(r), float(s)))
            if q < 1:
                scaled = response(a, chi, r, 1)
                assert max(abs(v) for row in scaled.values() for v in row) < mp.mpf("1e-30")
    fig = plt.figure(figsize=(2 * W + 0.22, 2.38))
    axs = [fig.add_axes([x, 0.201, 0.414, 0.719]) for x in (0.082, 0.572)]
    for j, ax in enumerate(axs):
        ax.set(xlim=(0, 1.02), xlabel="charge  $q=Q/M$")
        ax.xaxis.labelpad = 1.65
        ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1], ["0", "0.2", "0.4", "0.6", "0.8", "1"])
        if j == 0:
            ax.set(ylim=(-0.247, 1.088))
            ax.set_yticks(
                [-0.2, 0, 0.2, 0.4, 0.6, 0.8, 1], ["−0.2", "0", "0.2", "0.4", "0.6", "0.8", "1"]
            )
            ax.set_ylabel(r"applied ratio  $g/e$", labelpad=2)
            ax.axhline(0, linewidth=0.55, color=grey)
        else:
            ax.set(ylim=(0.448, 1.032))
            ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1], ["0.5", "0.6", "0.7", "0.8", "0.9", "1"])
            ax.set_ylabel(r"spin fraction  $s=a/\sqrt{M^2-Q^2}$", labelpad=2)
        for sg, col, style in [
            (-1, R, "-"),
            (1, G, (0, (3.2, 1.55))),
            (0, B, (0, (5.5, 1.6, 1.2, 1.6))),
        ]:
            a = np.asarray(rows[sg])[:, j]
            ax.plot(qs, a, color=col, lw=1.25, ls=style)
            ax.plot(1, a[-1], marker="o", mfc="white", mec=col if j else D, ms=3.3, mew=0.8)
        ax.text(
            0.05,
            0.977,
            "(a)" if j == 0 else "(b)",
            size=8.8,
            ha="left",
            va="top",
            transform=ax.transAxes,
        )

    for ax in axs:
        ax.axvline(q0, zorder=0, ls=(0, (1.6, 2.4)), lw=0.53, color="#919ba0")

    def at(sg, q, col):
        return q, float(np.interp(q, qs, np.asarray(rows[sg])[:, col]))

    l, r = axs
    callout(l, at(1, 0.24, 0), r"$g/e>q$", (0.205, 0.663), G)
    l.text(0.332, 0.405, r"$g/e=q$", ha="center", va="center", color=B, fontsize=8.1, rotation=24)
    callout(l, at(-1, 0.71, 0), r"$g/e<q$", (0.827, 0.309), R)
    callout(l, (q0, 0), r"electric tide alone", (0.503, -0.115), D, 8.25, marker=True)
    callout(r, at(1, 0.60, 1), r"$g/e>q$", (0.63, 0.658), G)
    r.text(0.827, 0.482, r"$g/e=q$", color=B, ha="center", va="center", fontsize=8.4)
    callout(r, at(-1, 0.70, 1), r"$g/e<q$", (0.581, 0.882), R)
    callout(
        r, (q0, s0), r"$q=0.20850$" + "\n" + r"$\chi=0.63265$", (0.345, 0.849), D, 8.25, marker=True
    )
    save(fig, "three_zeros")


if __name__ == "__main__":
    matched()
