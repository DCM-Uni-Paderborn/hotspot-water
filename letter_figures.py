"""Vector controls for the Letter and SI. Run after water_controls.py."""
import csv

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from water_controls import BASE, OUT, acf_pilot, counts, export, green, panel, purple, trace

mpl.rcParams.update({
    "font.size": 8.2, "font.family": "DejaVu Sans", "axes.linewidth": .65,
    "axes.spines.right": False, "axes.spines.top": False, "pdf.fonttype": 42,
    "mathtext.default": "regular", "lines.solid_capstyle": "round",
    "axes.labelpad": 3, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.edgecolor": "#435264", "axes.labelcolor": "#182b3b", "text.color": "#182b3b",
    "xtick.color": "#23394b", "ytick.color": "#23394b", "legend.frameon": False})
colors = ["#147550", "#526479", "#c64917", "#2657ad", "#85559a"]
marks = ["o", "s", "^", "D", "v"]
styles = ["-", "-", "-", (0, (3, 1.8)), (0, (1.3, 1.5))]


def save(fig, name):
    fig.savefig(OUT / (name + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


def key(fig, labels, ids, markers=False):
    items = [Line2D([], [], lw=1.6, marker=marks[i] if markers else None, markersize=4,
                    label=txt, color=colors[i], ls=styles[i]) for txt, i in zip(labels, ids)]
    fig.legend(handles=items, loc="upper center", ncol=len(ids), bbox_to_anchor=(.5, 1),
               handlelength=2.2, columnspacing=2, handletextpad=.5)


def title(ax, text):
    ax.grid(axis="y", color="#e2e8eb", lw=.65)
    ax.set_axisbelow(True)
    ax.set_title(text, fontsize=9.0, pad=8, loc="left", weight="bold")


def radial():
    # The pair traces are separate projections. Do not add them to the nine
    # molecular degrees of freedom. Register the color order from the legend.
    subsets = ["only_for_hydrogen_bond", "only_for_not_generate", "all_two_neighbor"]
    names = ["bonded", "nonbonded", "all"]
    data, checks, series = [], [], {}
    for j, token in enumerate(subsets):
        filename, = (BASE / "inputs/mode_projection_KE").glob(f"*{token}*.png")
        image = panel(filename)
        for i, (name, col) in enumerate(zip(["325 K", "S", "A"],
                                            [purple, (86, 180, 233), green]), 1):
            estimates = []
            for tolerance in (18, 8, 28):
                x, y = trace(image, col, [0, 25], [1.2, 1.6],
                             legend=(.45, .255), tol=tolerance)
                for start in [5, 10, 14]:
                    mask = (x >= start) & (x < 25)
                    center = y[mask].mean()
                    interp = np.mean(np.interp(np.linspace(start, 25, 1001), x, y))
                    checks.append([names[j], name, tolerance, start, center, interp])
                    if start == 5:
                        estimates += [center, interp]
                if tolerance == 18:
                    blocks = []
                    for t in range(5, 25, 2):
                        valid = (x >= t) & (x < t+2)
                        assert valid.sum() > 19
                        blocks.append(y[valid].mean())
                    series[j, i] = np.array(blocks)
            data.append([names[j], name, estimates[0], min(estimates), max(estimates),
                         *series[j, i]])
    export("pair_kinetics", "contacts state mean5_25 low high " +
           " ".join(f"from_{i}_ps" for i in range(5, 25, 2)), data)
    export("pair_sensitivity", "contacts state rgb_tolerance from_ps visible interpolated", checks)
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.55, 2.43), width_ratios=[1.55, 1])
    fig.subplots_adjust(left=.095, right=.97, top=.70, bottom=.23, wspace=.26)
    key(fig, ["325 K", "S", "A"], [1, 2, 3], markers=True)
    title(a, "(a)  Nonbonded neighbors")
    title(b, "(b)  Pair selection")
    for i, name in enumerate(["325 K", "S", "A"], 1):
        a.plot(np.arange(6, 25, 2), series[1, i], color=colors[i], lw=1.2,
               marker=marks[i], ms=3.4, ls=styles[i])
        b.scatter(np.arange(3)+(i-2)*.17, [data[3*j+i-1][2] for j in range(3)],
                  s=21, marker=marks[i], c=colors[i])
    for ax in (a, b):
        ax.set(ylim=(1.249, 1.413), yticks=[1.26, 1.30, 1.34, 1.38])
    a.set(xlim=(5, 25), xticks=[5, 10, 15, 20, 25], xlabel="Time (ps)",
          ylabel=r"$K_{\rm OO}$ (kJ mol$^{-1}$)")
    b.set(xlim=(-.48, 2.5))
    b.set_xticks(range(3), ["Bonded", "Non-\nbonded", "All"])
    save(fig, "pair_motion")


def preparation():
    contacts = counts()
    june, may = acf_pilot()
    fig = plt.figure(figsize=(6.47, 4.42))
    key(fig, ["300 K", "S", "A", "400 K"], [0, 2, 3, 4])
    for j, date in enumerate(["05-21", "06-03"]):
        a = fig.add_axes([.112+.475*j, .615, .374, .235])
        title(a, ["(a)  Start at 400 K", "(b)  Start at 300 K"][j])
        for state, index in zip(["300", "S", "A", "400"], [0, 2, 3, 4]):
            if j and state == "400":
                continue
            x, y = contacts[date, state]
            if state in ("300", "400"):
                a.axhline(y[x >= max(x)-15].mean(), color=colors[index], lw=1.35)
            else:
                t = np.arange(.5, 25, 1)
                a.plot(t, [y[abs(x-u) < .5].mean() for u in t],
                       color=colors[index], ls=styles[index], lw=1.45)
        a.set(xlim=(0, 25), ylim=(215 if j else 194, 232), xlabel="Time (ps)")
        if not j:
            a.set_ylabel("Bonds per 125 waters")
    for j, curves in enumerate([may, june]):
        b = fig.add_axes([.112+.475*j, .112, .374, .264])
        title(b, ["(c)  Start at 400 K", "(d)  Start at 300 K"][j])
        for (x, y), index in zip(curves, [0, 2, 3, 4]):
            ok = (x > .25) & (x < 6.5)
            b.plot(x[ok], y[ok], color=colors[index], ls=styles[index], lw=1.4)
        b.set(xlim=(.25, 6.5), ylim=(0, .51), xlabel="Lag (ps)")
        if not j:
            b.set_ylabel("Bond autocorrelation")
    save(fig, "preparation")


def spectroscopy():
    with (OUT / "spectral_resolution.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    fig, axes = plt.subplots(1, 2, figsize=(6.45, 2.92))
    fig.subplots_adjust(left=.098, right=.97, top=.742, bottom=.197, wspace=.37)
    key(fig, ["S", "A"], [2, 3], markers=True)
    for j, (ax, kind, metric, ylabel) in enumerate(zip(
            axes, ["XAS", "XES"], ["delta_height_pct", "delta_pp"],
            ["Peak height change (%)", "Band area change (pp)"])):
        title(ax, ["(a)  Absorption", "(b)  Emission"][j])
        ax.axhline(0, color="#8195a3", lw=.85)
        for i, state in enumerate(["S", "A"], 2):
            data = [r for r in rows if r["signal"] == kind and r["state"] == state]
            ax.plot([float(r["fwhm_eV"]) for r in data], [float(r[metric]) for r in data],
                    marker=marks[i], markersize=4, color=colors[i], ls=styles[i], lw=1.3)
        ax.set(xticks=[.1, .5, .8, 1.], xlabel="Gaussian width (eV)", ylabel=ylabel)
    save(fig, "spectroscopy")


def libration():
    pairs = np.loadtxt(OUT / "libration_pairs.csv", delimiter=",", skiprows=1)
    fig, axes = plt.subplots(1, 2, figsize=(6.38, 2.63))
    fig.subplots_adjust(left=.118, right=.974, top=.83, bottom=.212, wspace=.22)
    dx = pairs[:, -5]
    for j, a in enumerate(axes):
        dy = pairs[:, -4 if not j else -2]
        title(a, ["(a)  Variable lag, 355–695 cm$^{-1}$", "(b)  Fixed lag, 355–695 cm$^{-1}$"][j])
        a.axhline(0, color="#889eaa", lw=.8)
        a.axvline(0, color="#889eaa", lw=.8)
        a.scatter(dx, dy, s=22, color=colors[2+j], zorder=3)
        a.set(xlim=(-1.1, .95), ylim=(-7, 5), xlabel="Change in librational area (%)")
        a.text(.045, .896, f"$r$ = {np.corrcoef(dx,dy)[0,1]:.2f}", transform=a.transAxes,
               color=colors[2+j], weight="bold")
    axes[0].set_ylabel("Change in decay rate (%)")
    save(fig, "libration")


if __name__ == "__main__":
    radial()
    preparation()
    spectroscopy()
    libration()
