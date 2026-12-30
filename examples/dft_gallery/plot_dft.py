"""DFT plot templates. python plot_dft.py demo -o run"""

from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.stats import t as student
from scipy.interpolate import PchipInterpolator
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.transforms import ScaledTranslation
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import Patch

B, O, G = "#286793", "#CE603D", "#288374"
C = [B, O, G, "#775495"]
font = (
    "Times New Roman"
    if any(i.name == "Times New Roman" for i in font_manager.fontManager.ttflist)
    else "DejaVu Serif"
)
mpl.rcParams.update(
    {
        "font.family": font,
        "font.size": 9.5,
        "mathtext.fontset": "stix",
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "lines.linewidth": 1.15,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    }
)
kinds = "pdos dband cohp free_energy volcano charge neb scaling".split()
E = r"$E-E_{\mathrm{F}}$ (eV)"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def demo(p):
    p.mkdir(parents=True)
    (p / "SYNTHETIC").write_text("Synthetic data only")

    def csv(name, cols, rows):
        pd.DataFrame(rows, columns=cols.split()).to_csv(
            p / (name + ".csv"), index=False
        )

    x = np.linspace(-7, 4, 551)

    def g(a, w):
        return np.exp(-(((x - a) / w) ** 2))

    d = 1.3 * g(-3, 0.9) + 0.87 * g(-1.4, 0.52) + 0.48 * g(0.66, 0.68)
    o = 0.92 * g(-4.5, 0.8) + 0.44 * g(-2.65, 0.71) + 0.13 * g(0.52, 0.62)
    csv(
        "pdos",
        "orbital E up down",
        [
            (n, e, a, b)
            for n, u, v in [
                ("Metal 3d", d, 0.65 * d + 0.66 * g(0.68, 0.49)),
                ("O 2p", o, 0.87 * o),
            ]
            for e, a, b in zip(x, u, v)
        ],
    )
    csv("dband", "E dos", zip(x, d))
    csv(
        "cohp",
        "E cohp",
        zip(
            x,
            -1.5 * g(-4, 1.05)
            - 0.75 * g(-2.42, 0.4)
            + 0.43 * g(-0.83, 0.56)
            + 1.08 * g(1.29, 0.85),
        ),
    )
    states = ["Start", "*OOH", "*O", "*OH", "End"]
    csv(
        "free_energy",
        "model state G",
        [
            (n, s, v)
            for n, y in [
                ("Site A", [0, 0.27, -0.12, -0.46, -0.8]),
                ("Site B", [0, 0.65, 0.19, -0.07, -0.8]),
            ]
            for s, v in zip(states, y)
        ],
    )
    csv(
        "atoms",
        "state element x y z",
        [
            (s, k, a, 0, b)
            for s in states[1:4]
            for k, a, b in [
                ("Fe", 0, 0),
                ("N", -1.6, -0.18),
                ("N", 1.6, -0.18),
                ("O", 0, 1.66),
            ]
            + {
                "*OOH": [("O", 1.23, 2.35), ("H", 1.05, 3.27)],
                "*O": [],
                "*OH": [("H", 0.83, 2.1)],
            }[s]
        ],
    )
    csv(
        "bonds",
        "state i j",
        [
            (s, i, j)
            for s in states[1:4]
            for i, j in [(1, 2), (1, 3), (1, 4)]
            + {"*OOH": [(4, 5), (5, 6)], "*O": [], "*OH": [(4, 5)]}[s]
        ],
    )
    csv(
        "volcano",
        "x y activity",
        [
            (
                a,
                b,
                1.05
                - max(abs(a - 1) * 0.9, abs(b - 1.53) * 0.86, abs(b - a - 0.53) * 0.7),
            )
            for a in np.linspace(0, 2, 65)
            for b in np.linspace(0.5, 2.5, 65)
        ],
    )
    csv(
        "sites",
        "label x y",
        [("A", 0.95, 1.6), ("B", 0.43, 1.82), ("C", 1.6, 1.25), ("D", 1.28, 0.88)],
    )
    csv(
        "neb",
        "distance energy",
        zip(
            np.linspace(0, 4, 9), [0, 0.09, 0.31, 0.54, 0.62, 0.44, 0.13, -0.12, -0.18]
        ),
    )
    q = np.linspace(0.28, 1.76, 14)
    csv(
        "scaling",
        "OH OOH",
        zip(q, 0.88 * q + 3.27 + np.random.default_rng(5).normal(0, 0.15, len(q))),
    )
    a = np.linspace(-4, 4, 79)
    X, Y, Z = np.meshgrid(a, a, a, indexing="ij")

    def l(x, y, z):
        return np.exp(-((X - x) ** 2 + (Y - y) ** 2 + (Z - z) ** 2) / 0.67)

    rho = 0.021 * (l(-1.22, 0, 0) + l(1.22, 0, 0) - l(0, 0, 1.22) - l(0, 0, -1.22))
    for sign in [-1, 1]:
        rho += 0.009 * (
            l(1.92 * sign, 0.52, 0.51)
            + l(1.92 * sign, -0.52, -0.51)
            - l(0.51, 0.52, 1.92 * sign)
            - l(-0.51, -0.52, 1.92 * sign)
        )
    np.savez_compressed(
        p / "charge.npz", rho=rho, origin=[-4] * 3, steps=np.eye(3) * (a[1] - a[0])
    )


def read(p, name, cols, labels=""):
    d = pd.read_csv(p / (name + ".csv"), encoding="utf-8-sig", keep_default_na=False)[
        cols.split()
    ]
    check(len(d) > 0, "empty " + name)
    for key in d:
        if key in labels.split():
            d[key] = d[key].astype(str).str.strip()
            check(d[key].ne("").all(), key)
        else:
            d[key] = pd.to_numeric(d[key])
            check(np.isfinite(d[key]).all(), key)
    return d


def center(x, y):
    check(np.all(np.diff(x) > 0) and np.all(y >= 0) and np.any(y > 0), "invalid DOS")
    return trapezoid(x * y, x) / trapezoid(y, x)


def fit(x, y):
    n = len(x)
    check(n > 2 and np.ptp(x) > 0, "need three observations and varying x")
    m, b = np.polyfit(x, y, 1)
    u = np.linspace(min(x), max(x), 180)
    ss = np.sum((y - m * x - b) ** 2)
    h = student.ppf(0.975, n - 2) * np.sqrt(
        ss / (n - 2) * (1 / n + (u - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))
    )
    return u, m * u + b, h, m, b


def ball(ax, x, y, col, size=6):
    base = np.array(to_rgb(col))
    for i, t in enumerate(np.linspace(0, 0.94, 16)):
        color = base * (0.57 + 0.51 * min(1, t * 2))
        color = color + (1 - color) * (0.84 * t**2)
        shift = 0.125 * size * t / 72
        ax.scatter(
            x,
            y,
            s=(size * (1 - t)) ** 2,
            color=np.clip(color, 0, 1)[None, :],
            lw=0,
            zorder=6 + i * 0.01,
            transform=ax.transData
            + ScaledTranslation(-shift, shift, ax.figure.dpi_scale_trans),
        )


def fill(ax, x, y, c):
    if not np.any(y):
        return
    patch = ax.fill_between(x, 0, y, color="none")
    rgb = np.tile([*to_rgb(c), 1.0], (128, 1, 1))
    rgb[:, 0, 3] = np.linspace(0.05, 0.63, 128)
    if min(y) < 0:
        rgb = rgb[::-1]
    im = ax.imshow(
        rgb,
        extent=[min(x), max(x), min(0, min(y)), max(0, max(y))],
        origin="lower",
        aspect="auto",
        zorder=0.5,
    )
    im.set_clip_path(patch.get_paths()[0], ax.transData)


def curves(ax, p, k):
    ax.axvline(0, lw=0.8, ls="--", color=".32")
    ax.axhline(0, lw=0.65, color=".3")
    ax.set_xlabel(E)
    if k == "pdos":
        d = read(p, k, "orbital E up down", "orbital")
        check(
            d.orbital.nunique() <= 4 and (d[["up", "down"]] >= 0).all().all(),
            "supply nonnegative spin magnitudes, up to four orbitals",
        )
        grid = None
        for i, (name, g) in enumerate(d.groupby("orbital", sort=False)):
            x = g.E.to_numpy()
            check(
                len(x) > 1
                and np.all(np.diff(x) > 0)
                and (grid is None or np.array_equal(grid, x)),
                "check PDOS grids",
            )
            grid = x
            for y, label in [(g.up.to_numpy(), name), (-g.down.to_numpy(), None)]:
                fill(ax, x, y, C[i])
                ax.plot(x, y, color=C[i], label=label)
        lim = max(d.up.max(), d.down.max()) * 1.4
        check(lim > 0, "zero PDOS")
        ax.set(ylim=(-lim, lim), ylabel="PDOS (states/eV)")
        ax.legend(loc="upper left", ncols=2)
        for v, l in [(0.9, "Spin ↑"), (0.07, "Spin ↓")]:
            ax.text(0.97, v, l, ha="right", transform=ax.transAxes)
    elif k == "dband":
        d = read(p, k, "E dos")
        x, y = d.E.to_numpy(), d.dos.to_numpy()
        mu = center(x, y)
        fill(ax, x, y, B)
        ax.plot(x, y, color=B)
        ax.axvline(mu, ls="--", color=O)
        ax.set(ylim=(0, max(y) * 1.33), ylabel="d DOS (states/eV)")
        ax.text(
            mu,
            max(y) * 1.17,
            rf"$\varepsilon_d$ = {mu:.2f} eV",
            color=O,
            ha="center",
            bbox=dict(fc="white", ec="none", pad=2),
        )
    else:
        d = read(p, k, "E cohp")
        x, y = d.E.to_numpy(), -d.cohp.to_numpy()
        check(len(x) > 1 and np.all(np.diff(x) > 0), "increasing E required")
        for pos, c, label in [(True, B, "Bonding"), (False, O, "Antibonding")]:
            ax.fill_between(
                x,
                0,
                y,
                where=y >= 0 if pos else y <= 0,
                color=c,
                alpha=0.48,
                interpolate=True,
                label=label,
            )
        ax.plot(x, y, color="#223748", lw=0.9)
        ax.set_ylabel("−COHP")
        ax.margins(y=0.21)
        ax.legend(ncols=2, loc="upper left")
    ax.set_xlim(x[0], x[-1])


def energy(ax, p):
    d = read(p, "free_energy", "model state G", "model state")
    states = list(d.state.unique())
    check(2 <= len(states) and d.model.nunique() <= 4, "check models and states")
    n = len(states)
    lo, hi = d.G.min(), d.G.max()
    span = max(0.1, hi - lo)
    has = (p / "atoms.csv").exists()
    ax.set(
        xlim=(-0.55, n - 0.45),
        ylim=(lo - 0.16 * span, hi + (0.94 if has else 0.4) * span),
        xticks=range(n),
        xticklabels=states,
        ylabel="Relative free energy (eV)",
    )
    best = 0
    for i, (m, g) in enumerate(d.groupby("model", sort=False)):
        check(list(g.state) == states, "inconsistent state order")
        v = g.G.to_numpy(dtype=float)
        for j, y in enumerate(v):
            ax.plot(
                [j - 0.26, j + 0.26],
                [y, y],
                color=C[i],
                lw=2.1,
                label=m if not j else None,
            )
            if j:
                ax.plot([j - 0.74, j - 0.26], [v[j - 1], y], "--", color=C[i], lw=0.85)
                if y - v[j - 1] > best:
                    best = y - v[j - 1]
                    item = (j, v[j - 1], y, C[i], m)
    if best:
        j, y, z, c, m = item
        a = j - 0.84
        ax.plot([a, j - 0.26], [z, z], color=c, lw=0.6, ls=":")
        ax.annotate(
            "",
            (a, z),
            (a, y),
            arrowprops=dict(arrowstyle="<->", color=c, lw=1, shrinkA=0, shrinkB=0),
        )
        ax.text(
            a,
            z + 0.047 * span,
            f"+{best:.2f} eV",
            ha="center",
            color=c,
            fontsize=8,
            bbox=dict(fc="white", ec="none", pad=0.6),
        )
    ax.legend(ncols=2, loc="lower left", bbox_to_anchor=(0, 1.0), borderaxespad=0)
    if has:
        atoms = read(p, "atoms", "state element x y z", "state element")
        check(set(atoms.state) <= set(states), "atom state not found")
        palette = {
            "Fe": O,
            "Co": B,
            "N": "#5076C3",
            "O": "#DE3430",
            "C": "#484F60",
            "H": "#C6C9CE",
            "Zn": G,
        }
        bonds = (
            read(p, "bonds", "state i j", "state")
            if (p / "bonds.csv").exists()
            else None
        )
        if bonds is not None:
            check(set(bonds.state) <= set(atoms.state), "unknown bond state")
        width = max(1, np.ptp(atoms.x), np.ptp(atoms.z))
        for s, g in atoms.groupby("state"):
            sub = ax.inset_axes(
                [(states.index(s) + 0.55 - 0.49) / n, 0.68, 0.98 / n, 0.31]
            )
            sub.set_aspect("equal")
            sub.axis("off")
            for key, fn in [("x", sub.set_xlim), ("z", sub.set_ylim)]:
                mid = (min(atoms[key]) + max(atoms[key])) / 2
                fn(mid - width * 0.72, mid + width * 0.72)
            if bonds is not None:
                for pair in bonds[bonds.state == s].itertuples():
                    ids = [int(pair.i), int(pair.j)]
                    check(
                        ids == [pair.i, pair.j]
                        and 1 <= min(ids)
                        and max(ids) <= len(g)
                        and pair.i != pair.j,
                        "invalid bond",
                    )
                    points = g.iloc[np.array(ids) - 1]
                    sub.plot(points.x, points.z, color="#96A3AC", lw=2.2)
            for idx, r in enumerate(g.sort_values("y").itertuples()):
                ball(
                    sub,
                    r.x,
                    r.z,
                    palette.get(r.element, "#9778AC"),
                    7 if r.element == "H" else 13,
                )
        ax.text(
            0.012,
            0.97,
            str(d.model.iloc[0]) + "\n" + r"$xz$ view",
            transform=ax.transAxes,
            va="top",
            fontsize=8,
            color=".35",
        )


def surface(fig, p, iso):
    from skimage.measure import marching_cubes
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    ax = fig.add_subplot(projection="3d")
    with np.load(p / "charge.npz", allow_pickle=False) as f:
        rho, origin, M = (f[k] for k in ["rho", "origin", "steps"])
    check(
        rho.ndim == 3
        and M.shape == (3, 3)
        and origin.shape == (3,)
        and np.isfinite(rho).all()
        and abs(np.linalg.det(M)) > 0
        and np.isfinite(origin).all()
        and 0 < iso < min(rho.max(), -rho.min()),
        "check grid, units and ±isovalue",
    )
    clouds = []
    keys = []
    for sign, c, name in [(1, "#F7BD1D", "Accumulation"), (-1, "#20BCCA", "Depletion")]:
        v, faces, _, _ = marching_cubes(sign * rho, level=iso, allow_degenerate=False)
        v = v @ M + origin
        clouds.append(v)
        poly = Poly3DCollection(
            v[faces],
            facecolors=c,
            shade=True,
            antialiased=False,
            linewidths=0,
            rasterized=True,
        )
        ax.add_collection3d(poly)
        keys.append(Patch(color=c, label=name))
    v = np.vstack(clouds)
    span = np.ptp(v, axis=0)
    mid = (v.max(0) + v.min(0)) / 2
    for f, m in zip([ax.set_xlim, ax.set_ylim, ax.set_zlim], mid):
        f(m - max(span) * 0.53, m + max(span) * 0.53)
    ax.set_box_aspect([1] * 3, zoom=1.38)
    ax.view_init(18, -66)
    ax.set_proj_type("ortho")
    ax.set_axis_off()
    fig.legend(handles=keys, loc="upper center", bbox_to_anchor=(0.5, 0.935), ncols=2)
    fig.text(0.5, 0.042, rf"$\Delta\rho$ = ±{iso:g} e Å$^{{-3}}$", ha="center")


def render(k, p, iso):
    fig = plt.figure(figsize=(4.35, 3.14), layout="constrained")
    if (p / "SYNTHETIC").exists():
        fig.suptitle(
            "SYNTHETIC   /   " + k.replace("_", " ").upper(), color=".4", fontsize=8
        )
    if k == "charge":
        surface(fig, p, iso)
        return fig
    ax = fig.subplots()
    if k in kinds[:3]:
        curves(ax, p, k)
    elif k == "free_energy":
        energy(ax, p)
    elif k == "volcano":
        d = read(p, k, "x y activity")
        z = d.pivot(index="y", columns="x", values="activity")
        check(
            min(z.shape) > 1 and not z.isna().any().any() and np.ptp(z.values) > 0,
            "complete nonconstant grid required",
        )
        cmap = LinearSegmentedColormap.from_list(
            "terrain1", ["#16345D", "#518DB8", "#F6F7F2", "#F5BA76", "#CA5125"]
        )
        cf = ax.contourf(z.columns, z.index, z.values, levels=48, cmap=cmap)
        ax.contour(
            z.columns,
            z.index,
            z.values,
            levels=7,
            colors="#314559",
            linewidths=0.45,
            alpha=0.55,
        )
        fig.colorbar(cf, ax=ax, pad=0.035, label=r"$U_{\mathrm{L}}$ (V)")
        ax.set(
            xlabel=r"$\Delta G_{\mathrm{OH*}}$ (eV)",
            ylabel=r"$\Delta G_{\mathrm{O*}}-\Delta G_{\mathrm{OH*}}$ (eV)",
        )
        for r in read(p, "sites", "label x y", "label").itertuples():
            check(
                d.x.min() <= r.x <= d.x.max() and d.y.min() <= r.y <= d.y.max(),
                "site off grid",
            )
            ball(ax, r.x, r.y, "#253549", 7)
            ax.annotate(
                r.label,
                (r.x, r.y),
                xytext=(5, 4),
                textcoords="offset points",
                fontsize=8,
                bbox=dict(boxstyle="round,pad=.1", fc="white", alpha=0.82, ec="none"),
            )
    elif k == "neb":
        d = read(p, k, "distance energy")
        x = d.distance.to_numpy()
        y = d.energy.to_numpy() - d.energy.iloc[0]
        check(
            len(x) >= 3 and np.all(np.diff(x) > 0) and max(y) > max(0, y[-1]),
            "need ordered images and interior maximum",
        )
        u = np.linspace(x[0], x[-1], 400)
        ax.plot(u, PchipInterpolator(x, y)(u), color=B)
        ax.axhline(0, ls=":", lw=0.9, color=".5")
        for a, b in zip(x, y):
            ball(ax, a, b, B, 6.7)
        j = np.argmax(y)
        v = x[j]
        ax.annotate(
            "", (v, max(y)), (v, 0), arrowprops=dict(arrowstyle="<->", color=O, lw=1.1)
        )
        ax.text(
            v,
            0.48 * max(y),
            f"{max(y):.2f} eV",
            ha="center",
            color=O,
            bbox=dict(fc="white", ec="none", pad=1),
        )
        ax.margins(y=0.19)
        ax.set(xlabel="Path distance (Å)", ylabel="Relative energy (eV)")
    else:
        d = read(p, k, "OH OOH").sort_values("OH")
        x, y = d.OH.to_numpy(), d.OOH.to_numpy()
        u, f, h, m, b = fit(x, y)
        ax.fill_between(u, f - h, f + h, color=B, alpha=0.17, label="95% mean CI")
        ax.plot(u, f, color=B, label="OLS")
        for a, r in zip(x, y):
            ball(
                ax,
                a,
                r,
                np.array(to_rgb(B)) * (0.65 + 0.35 * (a - x.min()) / np.ptp(x))
                + 0.29 * (1 - (a - x.min()) / np.ptp(x)),
                6.4,
            )
        ax.set(
            xlabel=r"$\Delta G_{\mathrm{OH*}}$ (eV)",
            ylabel=r"$\Delta G_{\mathrm{OOH*}}$ (eV)",
        )
        ax.text(
            0.04, 0.92, f"y = {m:.2f}x {b:+.2f}    n = {len(x)}", transform=ax.transAxes
        )
        ax.margins(y=0.22)
        ax.legend(loc="lower right")
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kind", choices=["demo", "all"] + kinds)
    ap.add_argument("-i", "--input", type=Path)
    ap.add_argument("-o", "--out", type=Path, required=True)
    ap.add_argument("--iso", type=float, default=0.005)
    a = ap.parse_args()
    check((a.kind == "demo") == (a.input is None), "use -i DIR for real data only")
    check(
        not a.out.exists() or not any(a.out.iterdir()), "choose a new output directory"
    )
    a.out.mkdir(exist_ok=True, parents=True)
    p = a.input or a.out / "inputs"
    if not a.input:
        demo(p)
    for k in kinds if a.kind in ["all", "demo"] else [a.kind]:
        fig = render(k, p, a.iso)
        for ext in ["png", "svg", "pdf"]:
            fig.savefig(a.out / (k + "." + ext), dpi=360, transparent=k == "charge")
        plt.close(fig)
        print(k, "OK")


if __name__ == "__main__":
    main()
