"""Use analytic coefficients and the independently measured four-dimensional fields."""

from figures import *
import json

DATA = BASE.parent / "four_dimensions" / "data"


def load_table(name):
    return json.loads((DATA / (name + ".json")).read_text(encoding="utf8"))


def poly(row, x):
    return sum(float(Fraction(a)) * (1j * x) ** int(k) for k, a in row.items())


def contact(spin, m):
    y = spin * math.pi * m
    out = np.sqrt(1 - spin * spin)
    np.divide(y, np.tanh(y / np.sqrt(1 - spin * spin)), where=spin != 0, out=out)
    return out


def transfer(spin, m):
    return np.prod([1 + spin**2 * ((m / i) ** 2 - 1) for i in range(1, m)], axis=0)


def spec(m):
    if m == 6:
        data = load_table("gravity")
        return (
            math.sqrt(8841 / 731621),
            load_table("static")["gravity"],
            data["beta"],
            data["solid"]["6"],
        )
    a = load_table("electromagnetic")["metric"]
    return (
        math.sqrt((50 + 2 * math.sqrt(328441)) / 4553),
        load_table("static")["Maxwell"],
        a["beta"],
        a["alpha_solid"]["3"],
    )


def response(x, m):
    p = 1 - (731621 / 8841) * x * x if m == 6 else (288 + 100 * x * x - 4553 * x**4) / 288
    return p * transfer(x, m) * contact(x, m)


def single(ax, m=6, showwork=False):
    node, old, table, at = spec(m)
    kg = float(Fraction(old["decay"]))
    ag = float(Fraction(old["growth"]))
    if m == 6:
        xmax = 0.132
        pos = [0, 0.03, 0.06, 0.09, 0.12]
        lo, up = -3.1, 2.43
    else:
        xmax = 0.55
        pos = [0, 0.1, 0.2, 0.3, 0.4, 0.5]
        lo, up = -8.9, 9.15
    x = np.linspace(0, xmax, 901)
    val = response(x, m)
    con = poly(at, x).real / ag
    assert np.all(con >= 1.0 - 1.0e-11)
    ax.set(xlim=(0, xmax), ylim=(lo, up))
    ax.set_xticks(pos, ["0" if v == 0 else str(v) for v in pos])
    ax.set_yticks([-3, -2, -1, 0, 1, 2] if m == 6 else [-8, -4, 0, 4, 8])
    ax.axvline(node, lw=0.57, color="#8c949b", ls=(0, (2, 2)), zorder=0)
    ax.axhline(0, lw=0.56, color="#949ca3", zorder=0)
    ax.plot(x, con, color=R, ls=(0, (3, 1.8)), lw=1.05, label=r"Growth log   $A_{\rm C}/A_0$")
    if showwork:
        p = np.tanh(math.pi * (m // 3) * x / np.sqrt(1 - x * x))
        ax.plot(
            x,
            val * (1 + p**2) / (1 + 3 * p**2),
            color=G,
            ls=(0, (1.15, 1.2)),
            lw=1.1,
            label="Symmetric part",
        )
    ax.plot(x, val, color=B, lw=1.35, label=r"Resonant   $k_{\rm res}/k_0$")
    xs = np.array(
        [0.018, 0.044, 0.072, 0.094, 0.118, 0.129]
        if m == 6
        else [0.08, 0.20, 0.28, 0.345, 0.41, 0.475, 0.533]
    )
    independent = (
        poly(table, xs).imag * np.pi / (2 * np.tanh(m * np.pi * xs / np.sqrt(1 - xs * xs))) / kg
    )
    np.testing.assert_allclose(independent, response(xs, m), rtol=1e-12)
    ax.plot(xs, independent, ls="none", marker="o", mec=B, ms=3.35, mfc="white", mew=0.88, zorder=5)
    ax.plot(node, 0, ls="none", marker="o", mec=D, ms=3.7, mfc="white", mew=0.88, zorder=6)
    if m == 6:
        ax.annotate(
            r"$\chi_\star=0.10993$",
            xy=(node, -0.16),
            xytext=(0.103, -2.41),
            ha="right",
            va="center",
            fontsize=8.5,
            arrowprops={"arrowstyle": "->", "lw": 0.55, "color": D, "shrinkB": 1.8},
        )
    else:
        ax.annotate(
            r"$\chi_\star=0.51257$",
            xy=(node, -0.55),
            xytext=(0.497, -6.2),
            ha="right",
            va="center",
            fontsize=8.5,
            arrowprops={"arrowstyle": "->", "lw": 0.55, "color": D, "shrinkB": 1.8},
        )
    lines, txt = ax.get_legend_handles_labels()
    order = [len(lines) - 1, 0] + ([1] if showwork else [])
    ax.legend(
        [lines[j] for j in order],
        [txt[j] for j in order],
        loc="lower left",
        bbox_to_anchor=(0.018, 0.058),
        fontsize=7.75,
        labelspacing=0.25,
        borderaxespad=0.1,
        handlelength=1.85,
        handletextpad=0.5,
    )


def flips():
    for name, m, work in [("gravity", 6, False), ("electric", 3, False), ("work", 6, True)]:
        fig = plt.figure(figsize=(W, 2.33))
        ax = fig.add_axes([0.147, 0.185, 0.832, 0.78])
        single(ax, m, showwork=work)
        ax.set_xlabel(r"spin $\chi=a/M$", labelpad=1.5)
        ax.set_ylabel("ratio to the nonrotating value", labelpad=1.9, fontsize=8.5)
        save(fig, name)
    fig = plt.figure(figsize=(2 * W + 0.22, 2.31))
    axs = [fig.add_axes([b, 0.194, 0.424, 0.709]) for b in (0.061, 0.56)]
    for ax, m, title in zip(
        axs,
        [6, 3],
        [r"(a) Mass tide   $(2,2)^2(6,2)\,\to\,(6,6)$", r"(b) Electric tide   $(3,1)^3\,\to\,(3,3)$"],
    ):
        single(ax, m)
        ax.set_title(title, fontsize=8.35, pad=3)
        ax.set_xlabel(r"spin $\chi=a/M$", labelpad=1.5)
    axs[0].set_ylabel("ratio to the nonrotating value", labelpad=1.2, fontsize=8.6)
    save(fig, "two_zeros")


def charges():
    fig = plt.figure(figsize=(W, 2.5))
    ax = fig.add_axes([0.176, 0.179, 0.793, 0.78])
    q = np.linspace(0, 1, 1001)
    a = q**2
    grav = np.sqrt((70728 + 205786 * a + 67515 * a**2) / (5852968 + 523864 * a - 659120 * a**2))
    el = np.sqrt((8554 + 11683 * a) / (453024 - 116688 * a))
    assert np.all(grav[:-1] < el[:-1])
    assert abs(grav[-1] - el[-1]) < 1.0e-14
    ax.set(xlim=(0, 1.0), ylim=(0.0825, 0.263))
    ax.set_xticks(np.linspace(0, 1, 6), ["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_yticks([0.1, 0.14, 0.18, 0.22, 0.26])
    ax.fill_between(q, el, grav, facecolor="#dfe8ec")
    ax.fill_between(q, el, 0.27, facecolor="#f3f7f9")
    ax.plot(q, el, color=R, ls=(0, (4.3, 1.8)), lw=1.2)
    ax.plot(q, grav, color=B, lw=1.23)
    # Mark the roots of the measured logarithms from the full 18-grade
    # charged orbit equations. Their even conversion is finite and nonzero.
    table = json.loads((BASE.parent / "flow" / "data" / "decays.json").read_text(encoding="utf8"))[
        "3/5"
    ]

    def solve_root(co):
        coeff = np.zeros(7)
        for k, v in co.items():
            j = (int(k) - 1) // 2
            coeff[j] = (-1) ** j * float(Fraction(v))
        roots = np.polynomial.polynomial.polyroots(coeff)
        pos = [float(v.real) ** 0.5 for v in roots if abs(v.imag) < 1.0e-12 and 0 < v.real < 1]
        assert len(pos) == 1
        return pos[0]

    measured = [solve_root(row) for row in table]
    np.testing.assert_allclose(measured, [grav[600], el[600]], atol=5.0e-14, rtol=2.0e-13)
    ax.plot(0.6, measured[1], marker="s", mfc="white", mec=R, ms=3.7, mew=0.85)
    ax.plot(0.6, measured[0], marker="o", mfc="white", mec=B, ms=3.9, mew=0.85)
    ax.annotate(
        r"$k^{e}_{\rm res}=0$",
        xy=(0.319, el[319] + 0.002),
        xytext=(0.103, 0.193),
        ha="left",
        va="center",
        fontsize=9.65,
        color=R,
        arrowprops={"arrowstyle": "-", "lw": 0.64, "color": R, "shrinkA": 1},
    )
    ax.annotate(
        r"$k^{g}_{\rm res}=0$",
        xy=(0.702, grav[702] - 0.002),
        xytext=(0.611, 0.126),
        ha="center",
        va="center",
        fontsize=9.65,
        color=B,
        arrowprops={"arrowstyle": "-", "lw": 0.64, "color": B, "shrinkA": 1},
    )
    ax.text(0.33, 0.226, r"$(+,+)$", ha="center", color=GR, fontsize=8.3)
    ax.text(0.82, 0.104, r"$(-,-)$", ha="center", color=GR, fontsize=8.3)
    ax.text(0.165, 0.127, r"$(+,-)$", ha="center", va="center", color=D, fontsize=8.3)
    ax.set_xlabel(r"charge $q=Q/M$", labelpad=1.7)
    ax.set_ylabel(r"fraction of extremal spin $a/\sqrt{M^2-Q^2}$", labelpad=2.25, fontsize=8.35)
    save(fig, "charges")


def crossover():
    fig = plt.figure(figsize=(W, 2.44))
    ax = fig.add_axes([0.146, 0.191, 0.823, 0.77])
    ell = 6
    k = np.arange(0, 361)
    for ratio, col, dash in [
        (0, D, "-"),
        (0.006, B, (0, (3.0, 1.4))),
        (0.025, R, (0, (5, 1.5, 1.2, 1.5))),
        (0.1, G, (0, (1.4, 1.5))),
    ]:
        yr = (1 + ((k + ell + 2) * ratio) ** 2) ** (-0.5)
        ax.plot(k, yr, color=col, ls=dash, label=f"{ratio:g}")
    ax.set(xlim=(0, 360), ylim=(0, 1.056), xticks=np.arange(0, 361, 60))
    ax.legend(
        ncol=1,
        bbox_to_anchor=(0.975, 0.91),
        loc="upper right",
        borderpad=0.15,
        handlelength=2.0,
        handletextpad=0.6,
        labelspacing=0.19,
        title=r"$\kappa_H/|m\Omega_H|$",
        title_fontsize=8.2,
    )
    ax.set_xlabel(r"Taylor order $k$", labelpad=2)
    ax.set_ylabel("ratio to extremal growth", labelpad=2.2, fontsize=8.7)
    save(fig, "crossover")


if __name__ == "__main__":
    flips()
    charges()
    crossover()
