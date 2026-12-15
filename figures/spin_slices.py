"""Main figure: spin reverses the handedness of a Kerr tidal response.

Regenerates spin_slices.pdf and spin_slices.png.
Run:  python -B figures/spin_slices.py generated
"""

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

plt.rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 8.5,
        "axes.labelsize": 9,
        "axes.linewidth": 0.6,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    }
)

# ------------------------------------------------------------------ kernel
CHI_STAR = np.sqrt(56.0 / 179.0)


def coeff_a(chi):
    """In-phase linear coefficient; changes sign at CHI_STAR."""
    return 56.0 - 179.0 * np.asarray(chi) ** 2


def coeff_b(chi):
    """Quadrature linear coefficient; always positive."""
    return 28.0 + 707.0 * np.asarray(chi) ** 2


def kappa(chi):
    c2 = np.asarray(chi) ** 2
    return (896.0 / 325.0) * (1 - 0.75 * c2) * (1 + 248.0 * c2 / 7.0)


def response(z, chi):
    """f(z): the (3,3) induced mass moment up to a positive factor."""
    z = np.asarray(z, dtype=complex)
    return coeff_a(chi) * z.real + 1j * coeff_b(chi) * z.imag + kappa(chi) * z**3


def response_linear(psi, chi):
    """f/|z| as |z| -> 0 for the input z = |z| exp(-i psi)."""
    return coeff_a(chi) * np.cos(psi) - 1j * coeff_b(chi) * np.sin(psi)


def winding(r0, chi, n=20001):
    """Turns of the output coefficient per turn of arg z (nan on zeros)."""
    phase = np.linspace(0, 2 * np.pi, n)
    f = response(r0 * np.exp(1j * phase), chi)
    if np.min(np.abs(f)) < 1e-9 * np.max(np.abs(f)):
        return np.nan
    return (np.unwrap(np.angle(f))[-1] - np.angle(f[0])) / (2 * np.pi)


def lobe_angle(psi, chi):
    """Continuous azimuth of one positive lobe of Re[f exp(3 i phi)]."""
    return -np.unwrap(np.angle(response_linear(psi, chi))) / 3.0


def r_lower(chi):
    """|z| on the W = -1 / +1 boundary (chi >= CHI_STAR)."""
    return np.sqrt(np.clip(-coeff_a(chi), 0, None) / kappa(chi))


def r_upper(chi):
    """|z| on the W = +1 / +3 boundary."""
    return np.sqrt(coeff_b(chi) / kappa(chi))


# ------------------------------------------------------------------ design
# Every drawing of the response is one stationary experiment, viewed down the
# spin axis.  Blue = response turns with the input, vermilion = against it,
# grey = the critical spin where no orientation is selected.
BLUE, VERM, GREY, GOLD, INK = "#0072B2", "#D55E00", "#7A7A7A", "#E0A100", "#1A1A1A"
W_IN, H_IN = 6.90, 2.90
CHI_LO, CHI_HI = 0.20, 0.90


def ax_in(fig, x, y, w, h, **kw):
    """Axes placed in inches from the lower-left corner."""
    fw, fh = fig.get_size_inches()
    return fig.add_axes([x / fw, y / fh, w / fw, h / fh], **kw)


EPS = 0.42  # drawn lobe height relative to the undeformed circle
YMAX = 1.50  # half-height of a response row in units of that circle


def shape_coeff(psi, chi):
    """Coefficient that is drawn.

    Away from the critical spin only the orientation is drawn (|f| scaled
    out); at the critical spin the radius follows the true modulation |sin psi|.
    """
    if abs(chi - CHI_STAR) < 1e-9:
        return -1j * np.sin(psi)
    f = response_linear(psi, chi)
    return f / np.abs(f)


def rope(chi, color, nx=1501, ny=440, nphi=721):
    """Side elevation of the trefoils stacked along psi in [0, 2 pi].

    Vertical coordinate = Y, the viewer looks from +X; column j is exactly the
    projection of the slice at psi_j.  Returns an RGBA image.
    """
    psi = np.linspace(0, 2 * np.pi, nx)
    f = shape_coeff(psi, chi)
    phi = np.linspace(-np.pi, np.pi, nphi)
    mod = np.real(f[:, None] * np.exp(3j * phi[None, :]))
    # Keep the same relative lobe height and multiply the whole profile
    # by its amplitude, which is unity for the orientation-only rows.
    r = np.abs(f[:, None]) + EPS * mod
    ys, xs = r * np.sin(phi), r * np.cos(phi)
    grid = np.linspace(-YMAX, YMAX, ny)
    depth = np.full((ny, nx), -np.inf)
    tone = np.zeros((ny, nx))
    cols = np.arange(nx)
    for k in range(nphi - 1):  # depth buffer, segment by segment
        y0, y1, x0, x1 = ys[:, k], ys[:, k + 1], xs[:, k], xs[:, k + 1]
        lo = np.searchsorted(grid, np.minimum(y0, y1))
        hi = np.searchsorted(grid, np.maximum(y0, y1))
        for step in range(int((hi - lo).max())):
            i = lo + step
            ok = i < hi
            j, ii = cols[ok], i[ok]
            t = (grid[ii] - y0[ok]) / (y1[ok] - y0[ok])
            d = x0[ok] + t * (x1[ok] - x0[ok])
            front = d > depth[ii, j]
            depth[ii[front], j[front]] = d[front]
            tone[ii[front], j[front]] = mod[j[front], k]
    inside = np.isfinite(depth)
    solid = np.where(inside, depth, 0.0)
    gy = np.gradient(solid, grid, axis=0)
    gx = np.gradient(solid, axis=1) * nx / (2 * np.pi) * 0.35
    norm = np.sqrt(gx**2 + gy**2 + 1)
    shade = np.clip((0.30 * gx - 0.50 * gy + 0.81) / norm, 0, 1)
    level = 0.34 + 0.40 * shade + 0.26 * (tone + 1) / 2
    base = np.array(matplotlib.colors.to_rgb(color))[None, None, :]
    lv = level[..., None]
    rgb = np.where(
        lv < 0.68, base * lv / 0.68, base + (1 - base) * np.clip((lv - 0.68) / 0.32, 0, 1) * 0.80
    )
    return np.dstack([np.clip(rgb, 0, 1), inside.astype(float)])


def octupole_surface(ax, psi, scale, project, nth=200, nph=400):
    """Painter-sorted |U3| surface of the real m = 1 mass octupole."""
    th = np.linspace(0, np.pi, nth)
    ph = np.linspace(0, 2 * np.pi, nph)
    T, P = np.meshgrid(th, ph, indexing="ij")
    amp = np.sin(T) * (5 * np.cos(T) ** 2 - 1) * np.cos(P - psi) / (8 / 3 * np.sqrt(4 / 15))
    pts = (
        scale
        * np.abs(amp)[..., None]
        * np.stack([np.sin(T) * np.cos(P), np.sin(T) * np.sin(P), np.cos(T)], -1)
    )
    u, v, w = project(pts)
    uv = np.stack([u, v], -1)
    quads = np.stack([uv[:-1, :-1], uv[1:, :-1], uv[1:, 1:], uv[:-1, 1:]], 2).reshape(-1, 4, 2)
    a = np.gradient(np.stack([u, v, w], -1), axis=0)
    b = np.gradient(np.stack([u, v, w], -1), axis=1)
    n = np.cross(a, b)
    n /= np.linalg.norm(n, axis=-1, keepdims=True) + 1e-12
    n *= np.where(n[..., 2:] < 0, -1, 1)
    lit = np.clip(n @ np.array([-0.40, 0.55, 0.73]), 0, 1)[:-1, :-1].ravel()
    sign = amp[:-1, :-1].ravel() > 0
    pos, neg = (np.array(matplotlib.colors.to_rgb(c)) for c in (GOLD, "#66707A"))
    col = np.where(sign[:, None], pos, neg) * (0.45 + 0.55 * lit[:, None])
    col = np.clip(col + 0.45 * lit[:, None] ** 6, 0, 1)
    order = np.argsort(w[:-1, :-1].ravel())
    pc = matplotlib.collections.PolyCollection(
        quads[order],
        facecolors=col[order],
        edgecolors=col[order],
        linewidths=0.25,
        rasterized=True,
        zorder=4,
    )
    ax.add_collection(pc)


def draw_geometry(ax, psi=np.radians(52)):
    """Oblique view of the experiment: spin, fixed quadrupole, turned octupole."""
    az, el = np.radians(-82), np.radians(30)
    right = np.array([-np.sin(az), np.cos(az), 0])
    toward = np.array([np.cos(el) * np.cos(az), np.cos(el) * np.sin(az), np.sin(el)])
    up = np.cross(toward, right)

    def project(p):
        p = np.asarray(p, float)
        return p @ right, p @ up, p @ toward

    def line(p, q, **kw):
        (u0, v0, _), (u1, v1, _) = project(p), project(q)
        ax.plot([u0, u1], [v0, v1], solid_capstyle="round", **kw)

    def arrow(p, q, color, lw=1.2, z=5, scale=9):
        (u0, v0, _), (u1, v1, _) = project(p), project(q)
        ax.annotate(
            "",
            (u1, v1),
            (u0, v0),
            zorder=z,
            arrowprops=dict(
                arrowstyle="-|>", color=color, lw=lw, shrinkA=0, shrinkB=0, mutation_scale=scale
            ),
        )

    def circle(rad, a0=0, a1=2 * np.pi):
        s = np.linspace(a0, a1, 200)
        return project(np.stack([rad * np.cos(s), rad * np.sin(s), 0 * s], -1))[:2]

    u, v = circle(1.0)
    ax.fill(u, v, fc="#F1F1F1", ec="0.65", lw=0.6, zorder=0)
    # fixed quadrupole: tidal stretching along +-X
    for s in (1, -1):
        arrow([0.95 * s, 0, 0], [1.38 * s, 0, 0], INK, lw=2.0, z=3, scale=10)
    line([-0.95, 0, 0], [0.95, 0, 0], color=INK, lw=0.8, ls=(0, (4, 2)), zorder=2)
    # input direction psi
    d = np.array([np.cos(psi), np.sin(psi), 0])
    arrow(0 * d, 1.0 * d, GOLD, lw=1.5, z=3)
    u, v = circle(0.72, 0.0, psi - 0.06)
    ax.plot(u, v, color=INK, lw=0.8, zorder=3)
    ax.annotate(
        "",
        (u[-1], v[-1]),
        (u[-12], v[-12]),
        zorder=3,
        arrowprops=dict(
            arrowstyle="-|>", color=INK, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=6
        ),
    )
    # spin axis, octupole lobes and hole
    line([0, 0, -1.0], [0, 0, 0], color="0.55", lw=0.8, zorder=1)
    octupole_surface(ax, psi, 0.88, project)
    arrow([0, 0, 0.15], [0, 0, 1.32], INK, lw=1.3, z=6)
    ball = plt.Circle((0, 0), 0.17, fc="black", ec="white", lw=0.5, zorder=7)
    ax.add_patch(ball)
    ax.add_patch(plt.Circle((-0.055, 0.06), 0.035, fc="black", ec="none", zorder=8))
    return project


def draw_slice(ax, psi, chi, color, track=None, start=None):
    """End-on view (spin towards the reader) of one stationary experiment."""
    phi = np.linspace(0, 2 * np.pi, 721)
    f = shape_coeff(psi, chi)
    ax.plot(np.cos(phi), np.sin(phi), color="0.55", lw=0.6, ls=(0, (2, 2)), zorder=1)
    if abs(f) > 1e-6:
        r = abs(f) + EPS * np.real(f * np.exp(3j * phi))
        light = 0.72 + 0.28 * np.array(matplotlib.colors.to_rgb(color))
        ax.fill(r * np.cos(phi), r * np.sin(phi), fc=light, ec=color, lw=1.1, zorder=2)
    if track is not None:
        tip = (1 + EPS) * np.array([np.cos(track), np.sin(track)])
        ax.plot([0, tip[0]], [0, tip[1]], color=INK, lw=0.9, zorder=3)
        ax.plot(*tip, "o", mfc="white", mec=INK, mew=0.9, ms=4.2, zorder=6, clip_on=False)
    if start is not None:  # net turn since psi = 0
        s = np.linspace(start, track, 60)
        ax.plot(
            [0, np.cos(start) * (1 + EPS)],
            [0, np.sin(start) * (1 + EPS)],
            color=INK,
            lw=0.8,
            ls=(0, (1, 1.3)),
            zorder=3,
        )
        ax.plot(0.50 * np.cos(s[:-6]), 0.50 * np.sin(s[:-6]), color=INK, lw=0.8, zorder=3)
        ax.annotate(
            "",
            0.50 * np.array([np.cos(s[-1]), np.sin(s[-1])]),
            0.50 * np.array([np.cos(s[-12]), np.sin(s[-12])]),
            zorder=3,
            arrowprops=dict(
                arrowstyle="-|>", color=INK, lw=0.6, shrinkA=0, shrinkB=0, mutation_scale=5
            ),
        )
    ax.add_patch(plt.Circle((0, 0), 0.26, fc="black", ec="none", zorder=4))
    ax.set(xlim=(-YMAX, YMAX), ylim=(-YMAX, YMAX), aspect="equal")
    ax.axis("off")


def main_figure():
    fig = plt.figure(figsize=(W_IN, H_IN))
    page = ax_in(fig, 0, 0, W_IN, H_IN)  # annotation layer, in inches
    page.set(xlim=(0, W_IN), ylim=(0, H_IN))
    page.axis("off")
    page.text(0.04, 2.82, "(a)", va="top", fontsize=9)
    page.text(1.92, 2.82, "(b)", va="top", fontsize=9)

    # (a) the experiment
    ga = ax_in(fig, 0.02, 0.56, 1.80, 2.16)
    ga.set(xlim=(-1.45, 1.45), ylim=(-1.62, 1.86), aspect="equal")
    ga.axis("off")
    draw_geometry(ga)
    ga.text(0.09, 1.17, r"spin $X^3$", ha="left", va="center")
    ga.text(1.34, -0.30, r"$X^1$", ha="center", va="center")
    ga.text(1.10, 0.14, r"$\psi$", ha="center", va="center")
    page.text(0.92, 0.60, "quadrupole along $X^1$", ha="center", va="center", fontsize=8)
    page.text(
        0.92,
        0.43,
        r"octupole turned by $\psi$",
        ha="center",
        va="center",
        fontsize=8,
        color="#8A6200",
    )

    # (b) the responses: slice | stacked slices | slice
    row_h, gap, y0 = 0.68, 0.05, 0.40
    xl, xr, xe, wr = 2.74, 3.54, 6.16, 2.50
    fine = np.linspace(0, 2 * np.pi, 1441)
    deg = np.degrees(fine)
    third = 2 * np.pi / 3
    rows = (
        (CHI_LO, BLUE, 0.0, rf"$\chi={CHI_LO:.1f}$", "with input", "+120\N{DEGREE SIGN}"),
        (CHI_STAR, "#5E5E5E", 0.0, r"$\chi=\chi_{*}$", "fixed axis", "two zeros"),
        (
            CHI_HI,
            VERM,
            third,
            rf"$\chi={CHI_HI:.1f}$",
            "against input",
            "\N{MINUS SIGN}120\N{DEGREE SIGN}",
        ),
    )
    for n, (c, col, shift, name, verdict, turn) in enumerate(rows):
        y = y0 + (2 - n) * (row_h + gap)
        left = ax_in(fig, xl, y, row_h, row_h)
        mid = ax_in(fig, xr, y, wr, row_h)
        end = ax_in(fig, xe, y, row_h, row_h)
        yc = y + row_h / 2
        page.text(2.30, yc + 0.17, name, ha="center", va="center", fontsize=9)
        page.text(2.30, yc, verdict, ha="center", va="center", color=col)
        page.text(2.30, yc - 0.17, turn, ha="center", va="center", color=col)
        critical = c == CHI_STAR
        lobe = lobe_angle(fine, c) + shift  # same pattern, near-side lobe
        draw_slice(left, 0.0, c, col, None if critical else lobe[0])
        draw_slice(
            end, 2 * np.pi, c, col, None if critical else lobe[-1], None if critical else lobe[0]
        )
        mid.imshow(
            rope(c, col),
            origin="lower",
            aspect="auto",
            interpolation="antialiased",
            extent=(0, 360, -YMAX, YMAX),
        )
        mid.set(xlim=(0, 360), ylim=(-YMAX, YMAX))
        mid.axis("off")
        if critical:
            mid.plot(
                [0, 180, 360],
                [0, 0, 0],
                "o",
                ms=3.2,
                mfc="white",
                mew=0.75,
                mec=INK,
                zorder=6,
                clip_on=False,
            )
        if not critical:
            yy = (1 + EPS) * np.sin(lobe)
            front = np.cos(lobe) >= 0
            mid.plot(deg, np.where(front, yy, np.nan), color=INK, lw=1.0)
            mid.plot(deg, np.where(front, np.nan, yy), color=INK, lw=0.9, ls=(0, (2, 1.5)))
            mid.plot(
                [0, 360],
                yy[[0, -1]],
                "o",
                mfc="white",
                mec=INK,
                mew=0.9,
                ms=4.2,
                clip_on=False,
                zorder=6,
            )

    # input dials above, angle scale below
    yd = 2.70
    page.text(2.30, yd, "input", ha="center", va="center", color="#8A6200")
    for q in range(5):
        x = xr + wr * q / 4
        d = 0.10 * np.array([np.cos(q * np.pi / 2), np.sin(q * np.pi / 2)])
        page.add_patch(plt.Circle((x, yd), 0.115, fc="none", ec="0.7", lw=0.6))
        page.annotate(
            "",
            (x + d[0], yd + d[1]),
            (x - d[0], yd - d[1]),
            arrowprops=dict(
                arrowstyle="-|>", color=GOLD, lw=1.4, shrinkA=0, shrinkB=0, mutation_scale=7
            ),
        )
        page.plot([x, x], [0.345, 0.385], color=INK, lw=0.6)
        page.text(x, 0.26, f"{90 * q}\N{DEGREE SIGN}", ha="center", va="center", fontsize=8)
    page.plot([xr, xr + wr], [0.385, 0.385], color=INK, lw=0.6)
    page.text(
        xr + wr / 2,
        0.09,
        r"orientation $\psi$ of the applied octupole",
        ha="center",
        va="center",
        fontsize=8.5,
    )
    for x, lab in ((xl, "$\\psi=0$\N{DEGREE SIGN}"), (xe, "$\\psi=360$\N{DEGREE SIGN}")):
        page.text(x + row_h / 2, 0.26, lab, ha="center", va="center", fontsize=8)

    import sys

    folder = sys.argv[1] if len(sys.argv) > 1 else HERE
    os.makedirs(folder, exist_ok=True)
    stem = os.path.join(folder, "spin_slices")
    fig.savefig(
        stem + ".pdf",
        dpi=600,
        metadata={"CreationDate": None, "ModDate": None, "Author": "Alan Zhang"},
    )
    fig.savefig(stem + ".png", dpi=600, metadata={"Software": None})
    plt.close(fig)


if __name__ == "__main__":
    main_figure()
    for c in (0.0, 0.3, CHI_STAR, 0.7, 0.9, 0.99):
        print(
            f"chi={c:.4f} a={coeff_a(c):9.3f} b={coeff_b(c):9.3f} "
            f"kappa={kappa(c):8.3f} r_lo={r_lower(c):.4f} r_up={r_upper(c):.4f} "
            f"W(0.05)={winding(0.05, c):.3f}"
        )
