"""Render one CSV or a deterministic synthetic gallery. No Origin license required."""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

C = ["#2E719D", "#D16A49", "#317E72", "#7B5895", "#A26A25"]
SCHEMA = {
    "cycling": "cell segment cycle charge_V discharge_V",
    "gap": "stage charge_V discharge_V",
    "nyquist": "cell frequency_Hz real_ohm imag_ohm",
    "spectra": "condition shift_cm1 intensity",
    "drt": "time_h tau_s gamma_ohm voltage_V",
    "ragone": "cell power_W_kg energy_Wh_kg",
    "pdos": "orbital E_minus_Ef_eV dos_states_eV",
    "free_energy": "model state G_eV",
}
labels = {"orbital", "cell", "segment", "stage", "condition", "model", "state"}


def demo():
    out = {k: [] for k in SCHEMA}
    for i, name in enumerate(["Cell A", "Cell B"]):
        for n in range(1, 61):
            x = n / 60
            out["cycling"].append(
                (
                    name,
                    1 + (n > 24),
                    n,
                    1.97 + 0.09 * i + (0.04 + 0.12 * i) * x + 0.012 * np.sin(n / 3),
                    1.22 - 0.04 * i - (0.05 + 0.09 * i) * x,
                )
            )
        for f in np.logspace(5, -2, 90):
            w = 2j * np.pi * f
            z = (
                1
                + i * 0.45
                + (1.5 + i) / (1 + w * 0.00022)
                + (14 + 7 * i) / (1 + w * 0.5)
            )
            out["nyquist"].append((name, f, z.real, z.imag))
        for p in [40, 100, 280, 700, 1600]:
            out["ragone"].append((name, p, (230 - 48 * i) / (1 + (p / 1100) ** 0.9)))
    for j, t in enumerate(["Start", "End"]):
        out["gap"].append((t, 2 + 0.03 * j, 1.2 - 0.02 * j))
    for j in range(5):
        for x in np.linspace(900, 1850, 320):
            out["spectra"].append(
                (
                    f"{j*2} h",
                    x,
                    (1 + j * 0.09) * np.exp(-(((x - 1345 - j * 4) / 55) ** 2))
                    + 0.8 * np.exp(-(((x - 1590) / 38) ** 2)),
                )
            )
    for t in np.linspace(0, 10, 61):
        for y in np.linspace(-5, 2, 90):
            g = 2 * np.exp(-(((y + 3) / 0.48) ** 2)) + (1 + 0.35 * t) * np.exp(
                -(((y + 0.9 - 0.08 * t) / 0.65) ** 2)
            )
            out["drt"].append(
                (t, 10**y, np.nan if 4 < t < 4.6 else g, 1.2 + 0.65 * (int(t) % 2))
            )
    for name, vals in [
        ("Site A", [0, 0.32, 0.14, -0.22, -0.48]),
        ("Site B", [0, 0.6, 0.03, 0.2, -0.48]),
    ]:
        for st, y in zip(["Initial", "*OOH", "*O", "*OH", "Final"], vals):
            out["free_energy"].append((name, st, y))
    for i, orb in enumerate(["O 2p", "Metal 3d"]):
        for e in np.linspace(-7, 4, 301):
            out["pdos"].append(
                (
                    orb,
                    e,
                    2 * np.exp(-(((e + 4 - i * 3) / 1.5) ** 2))
                    + 1.1 * np.exp(-(((e - 1 - i) / 0.9) ** 2)),
                )
            )
    return {k: pd.DataFrame(v, columns=SCHEMA[k].split()) for k, v in out.items()}


def validate(kind, d):
    d = d[SCHEMA[kind].split()].copy()
    if d.empty:
        raise ValueError("empty file")
    for key in d:
        if key in labels:
            if d[key].isna().any() or d[key].astype(str).str.strip().eq("").any():
                raise ValueError(key)
        else:
            d[key] = pd.to_numeric(d[key], errors="raise")
            if np.isinf(d[key]).any() or (key != "gamma_ohm" and d[key].isna().any()):
                raise ValueError(key)
    for key in ["tau_s", "frequency_Hz", "energy_Wh_kg", "power_W_kg"]:
        if key in d and (d[key] <= 0).any():
            raise ValueError(key + " must be positive")
    for key in ["cell", "model", "condition", "orbital"]:
        if key in d and d[key].nunique() > 5:
            raise ValueError("split into panels of up to five series")
    return d


def groups(d, key="cell"):
    for i, (name, g) in enumerate(d.groupby(key, sort=False)):
        yield str(name), g, C[i]


def gap_values(d):
    if len(d) != 2:
        raise ValueError("two stages required")
    a, b = 1000 * np.diff(d[["charge_V", "discharge_V"]].to_numpy(), axis=0)[0]
    return np.array([a, -b, a - b])


def dots(ax, x, y, color, size, style, progress=None):
    from matplotlib.transforms import ScaledTranslation

    x, y = np.asarray(x), np.asarray(y)
    base = np.array(mpl.colors.to_rgb(color))
    if style == "flat":
        ax.scatter(x, y, s=size**2, c=[base], lw=0, zorder=4)
        return
    tone = np.tile(base, (len(x), 1))
    if style == "gradient" and progress is not None:
        t = np.asarray(progress)[:, None]
        tone = (tone + (1 - tone) * 0.40 * (1 - t)) * (1 - 0.18 * t)
    for j in range(12):
        u = j / 12
        fill = tone * (0.70 + 0.30 * min(1, 3 * u))
        fill += (1 - fill) * (0.84 * u**2.6)
        shift = size * 0.20 * u / 72
        ax.scatter(
            x,
            y,
            s=(size * (1 - u)) ** 2,
            c=fill,
            lw=0,
            zorder=4 + j * 0.01,
            transform=ax.transData
            + ScaledTranslation(-shift, shift, ax.figure.dpi_scale_trans),
        )


def trace(ax, x, y, name, c, size, style, t=None, ls="-", stride=1):
    x, y = np.asarray(x), np.asarray(y)
    ids = np.unique(np.r_[np.arange(0, len(x), stride), len(x) - 1])
    if ax.get_aspect() == 1 and len(ids) > 2:
        span = max(np.ptp(x), np.ptp(y))
        keep = [0]
        for k in ids[1:-1]:
            if (
                min(np.hypot(x[k] - x[j], y[k] - y[j]) for j in keep + [-1])
                > span * 0.045
            ):
                keep.append(k)
        ids = np.array(keep + [len(x) - 1])
    ax.plot(
        x,
        y,
        lw=1.15,
        ls=ls,
        color=c,
        label=name,
        marker="o",
        ms=size * 0.83,
        markevery=[],
        mec="none",
    )
    dots(ax, x[ids], y[ids], c, size, style, None if t is None else np.asarray(t)[ids])


def render(kind, d, band=None, style="gradient"):
    d = validate(kind, d)
    fig = plt.figure(figsize=(5.1, 3.65), layout="constrained")
    if kind == "cycling":
        a, b = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [1.5, 1]})
        breaks = set()
        for name, g, c in groups(d):
            if g.cycle.diff().le(0).any():
                raise ValueError("cumulative cycles must increase")
            block = (g.segment.ne(g.segment.shift()) | g.cycle.diff().ne(1)).cumsum()
            for j, (_, v) in enumerate(g.groupby(block)):
                if j:
                    breaks.add(v.cycle.iloc[0] - 0.5)
                q = (v.cycle - d.cycle.min()) / max(1, np.ptp(d.cycle))
                stride = max(1, int(np.ceil(len(g) / 20)))
                trace(
                    a,
                    v.cycle,
                    v.charge_V,
                    name if not j else None,
                    c,
                    5,
                    style,
                    q,
                    stride=stride,
                )
                trace(a, v.cycle, v.discharge_V, None, c, 5, style, q, "--", stride)
                trace(
                    b,
                    v.cycle,
                    v.charge_V - v.discharge_V,
                    None,
                    c,
                    5,
                    style,
                    q,
                    stride=stride,
                )
        for t in sorted(breaks):
            for ax in [a, b]:
                ax.axvline(t, color=".5", lw=0.8, ls=":")
        a.set_ylabel("Voltage (V)")
        a.legend(
            ncols=2, loc="lower center", bbox_to_anchor=(0.5, 1.0), borderaxespad=0
        )
        b.set(xlabel="Cycle number", ylabel="Gap (V)")
    elif kind == "gap":
        a = fig.subplots()
        v = gap_values(d)
        base = [0, v[0], 0]
        a.bar(range(3), v, bottom=base, color=[C[0], C[1], C[2]], width=0.6)
        for i, y in enumerate(v[:2]):
            a.plot([i + 0.3, i + 0.7], [base[i] + y] * 2, ":", color=".4")
        for i, y in enumerate(v):
            a.annotate(
                f"{y:+.2f}",
                (i, base[i] + y),
                xytext=(0, 5 if y >= 0 else -5),
                textcoords="offset points",
                ha="center",
                va="bottom" if y >= 0 else "top",
            )
        a.axhline(0, color=".4", lw=0.7)
        a.margins(y=0.23)
        a.set(
            xticks=range(3),
            xticklabels=["Charge", "−Discharge", "Total"],
            ylabel="Change in voltage gap (mV)",
            title=f"{d.stage.iloc[0]} → {d.stage.iloc[1]}",
        )
    elif kind == "nyquist":
        a = fig.subplots()
        b = a.inset_axes([0.075, 0.65, 0.405, 0.29])
        cutoff = d.frequency_Hz.max() / 100
        for ax in [a, b]:
            ax.set_aspect("equal", adjustable="box")
        for name, g, c in groups(d):
            g = g.sort_values("frequency_Hz", ascending=False)
            for ax, v in [(a, g), (b, g[g.frequency_Hz >= cutoff])]:
                if len(v):
                    trace(
                        ax,
                        v.real_ohm,
                        -v.imag_ohm,
                        name,
                        c,
                        4.5 if ax == a else 3.6,
                        style,
                        stride=max(1, len(v) // (24 if ax == a else 9)),
                    )
        a.set(xlabel="Z′ (Ω)", ylabel="−Z″ (Ω)")
        b.set_title(f"≥ {cutoff:g} Hz", fontsize=9)
        b.tick_params(labelsize=7)
        a.legend(loc="upper right")
        a.set_ylim(top=a.get_ylim()[1] + np.ptp(d.imag_ohm) * 1.3)
    elif kind == "spectra":
        a = fig.subplots()
        offset = np.ptp(d.intensity) * 1.08
        if not offset:
            raise ValueError("flat spectra")
        for i, (name, g, _) in enumerate(groups(d, "condition")):
            g = g.sort_values("shift_cm1")
            y = g.intensity + offset * i
            c = mpl.colors.LinearSegmentedColormap.from_list(
                "series", ["#48396B", "#366FA2", "#288686", "#B97442", "#A44240"]
            )(i / max(1, d.condition.nunique() - 1))
            a.plot(g.shift_cm1, y, color=c)
            a.annotate(
                name,
                (g.shift_cm1.iloc[-1], y.iloc[-1]),
                xytext=(6, 0),
                textcoords="offset points",
                va="center",
                color=c,
            )
        if band is not None:
            if not d.shift_cm1.min() <= band[0] < band[1] <= d.shift_cm1.max():
                raise ValueError("band outside x range")
            a.axvspan(*band, color=C[1], alpha=0.1)
        a.margins(x=0.15)
        a.set(
            xlabel="Raman shift (cm⁻¹)", ylabel="Intensity + offset (a.u.)", yticks=[]
        )
    elif kind == "drt":
        if d.groupby("time_h").voltage_V.nunique().max() != 1:
            raise ValueError("voltage conflict")
        z = d.pivot(index="tau_s", columns="time_h", values="gamma_ohm")
        if min(z.shape) < 2 or not z.notna().any().any():
            raise ValueError("incomplete grid")
        grid = fig.add_gridspec(2, 2, height_ratios=[1, 3], width_ratios=[3, 1])
        a = fig.add_subplot(grid[1, 0])
        b = fig.add_subplot(grid[0, 0], sharex=a)
        r = fig.add_subplot(grid[1, 1], sharey=a)
        u = z.columns.to_numpy()
        y = np.log10(z.index.to_numpy())

        def edges(x):
            h = np.diff(x) / 2
            return np.r_[x[0] - h[0], x[:-1] + h, x[-1] + h[-1]]

        a.set_facecolor("#eeeeee")
        mesh = a.pcolormesh(
            edges(u),
            10 ** edges(y),
            z.to_numpy(),
            cmap=mpl.colors.LinearSegmentedColormap.from_list(
                "drt",
                ["#192F50", "#397095", "#6DABAE", "#EFE9CF", "#EBA460", "#A33831"],
            ),
        )
        a.set(yscale="log", xlabel="Time (h)", ylabel="τ (s)")
        b.plot(u, d.groupby("time_h").voltage_V.first().reindex(u), color=C[0])
        b.set_ylabel("Voltage (V)")
        b.tick_params(labelbottom=False)
        r.tick_params(labelleft=False)
        r.set_xlabel("γ (Ω)")
        valid = u[z.notna().any().values]
        for t, c in zip(np.unique([valid[0], valid[-1]]), [C[1], C[0]]):
            b.axvline(t, color=c, ls=":")
            r.plot(z[t], z.index, color=c, label=f"{t:g} h")
        r.legend(loc="lower right", fontsize=8)
        host = fig.add_subplot(grid[0, 1])
        host.set_axis_off()
        bar = fig.colorbar(
            mesh,
            cax=host.inset_axes([0.04, 0.52, 0.91, 0.22]),
            orientation="horizontal",
        )
        bar.ax.set_title("γ (Ω)", fontsize=10)
        mesh.set_rasterized(True)
    elif kind == "ragone":
        a = fig.subplots()
        for name, g, c in groups(d):
            g = g.sort_values("power_W_kg")
            a.set(xscale="log", yscale="log")
            p = np.log10(g.power_W_kg)
            trace(
                a,
                g.power_W_kg,
                g.energy_Wh_kg,
                name,
                c,
                7.5,
                style,
                (p - p.min()) / max(1e-12, np.ptp(p)),
            )
        a.set(xlabel="Specific power (W kg⁻¹)", ylabel="Specific energy (Wh kg⁻¹)")
        a.legend(loc="lower left")
        xmin, xmax = a.get_xlim()
        ymin, ymax = a.get_ylim()
        for h, lab in [(1, "1 h"), (1 / 6, "10 min"), (1 / 60, "1 min")]:
            l = max(xmin, ymin / h)
            u = min(xmax, ymax / h)
            if u / l > 1.35:
                a.plot([l, u], [l * h, u * h], ":", color=".65", zorder=0)
                p = l * (u / l) ** 0.23
                a.text(p, p * h, lab, fontsize=8, color=".35", clip_on=True)
        a.set(xlim=(xmin, xmax), ylim=(ymin, ymax))
    elif kind == "pdos":
        a = fig.subplots()
        grid = None
        for name, g, c in groups(d, "orbital"):
            g = g.sort_values("E_minus_Ef_eV")
            e = g.E_minus_Ef_eV.to_numpy()
            density = g.dos_states_eV.to_numpy()
            if (
                len(e) < 2
                or np.any(np.diff(e) <= 0)
                or (grid is not None and not np.array_equal(e, grid))
            ):
                raise ValueError("PDOS grids differ or repeat")
            grid = e
            a.plot(e, density, color=c, label=name)
            a.fill_between(e, 0, density, color=c, alpha=0.16)
        a.axvline(0, color=".4", ls="--", lw=1)
        a.set(xlabel=r"$E-E_{\mathrm{F}}$ (eV)", ylabel="PDOS (states/eV)")
        a.legend(loc="upper right")
        a.margins(y=0.2)
    else:
        a = fig.subplots()
        states = list(d.state.unique())
        for name, g, c in groups(d, "model"):
            if list(g.state) != states or len(states) < 2:
                raise ValueError("state order mismatch")
            for j, v in enumerate(g.G_eV):
                a.plot(
                    [j - 0.28, j + 0.28],
                    [v, v],
                    lw=2.3,
                    color=c,
                    label=name if j == 0 else None,
                )
                if j:
                    a.plot(
                        [j - 0.72, j - 0.28],
                        [g.G_eV.iloc[j - 1], v],
                        ls="--",
                        lw=1,
                        color=c,
                    )
        a.set(
            xticks=range(len(states)),
            xticklabels=states,
            ylabel="Relative free energy (eV)",
        )
        a.legend(ncols=2)
        a.margins(y=0.22)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["demo", *SCHEMA])
    parser.add_argument("--csv", type=Path)
    parser.add_argument(
        "--style", choices=["flat", "sphere", "gradient"], default="gradient"
    )
    parser.add_argument("--band", type=float, nargs=2, metavar=("LOW", "HIGH"))
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.band and args.kind not in ("spectra", "demo"):
        parser.error("--band requires spectra")
    if (args.kind == "demo") != (args.csv is None):
        parser.error("use demo alone or a plot name with --csv")
    data = (
        demo()
        if args.kind == "demo"
        else {args.kind: pd.read_csv(args.csv, encoding="utf-8-sig")}
    )
    if any(args.out.glob("*")):
        parser.error("choose a new or empty output folder")
    args.out.mkdir(parents=True, exist_ok=True)
    font = (
        "Times New Roman"
        if any(f.name == "Times New Roman" for f in font_manager.fontManager.ttflist)
        else "DejaVu Serif"
    )
    mpl.rcParams.update(
        {
            "font.family": font,
            "font.size": 11,
            "legend.frameon": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
        }
    )
    for k, d in data.items():
        band = args.band if k == "spectra" else None
        if args.kind == "demo" and k == "spectra" and band is None:
            band = [1315, 1390]
        fig = render(k, d, band, args.style)
        if args.kind == "demo":
            fig.suptitle("Synthetic example", fontsize=9, color=".4")
        d.to_csv(args.out / (k + ".csv"), index=False)
        for ext in ["png", "svg", "pdf"]:
            fig.savefig(args.out / (k + "." + ext), dpi=350)
        plt.close(fig)


if __name__ == "__main__":
    main()
