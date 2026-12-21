"""Assemble the four main figures from Hongqing Zhao's original plots and tables.

Run after hotspot_analysis.py, water_controls.py and letter_figures.py.
No MD trajectories or individual electronic-structure results are reconstructed.
"""
import csv

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from PIL import Image

from letter_figures import BASE, OUT, colors, marks, save, styles, title
from water_controls import counts, export, green, panel, purple, trace


def source(folder, identifier):
    name, = (BASE / "inputs" / folder).glob(f"*{identifier}*.png")
    return panel(name)


def projected_spectra():
    fig, axes = plt.subplots(1, 2, figsize=(6.55, 2.48))
    fig.subplots_adjust(left=.085, right=.973, bottom=.21, top=.71, wspace=.23)
    rows = []
    # The panels have different ordinate scales. Zero is the labeled zero tick,
    # not the frame (the original figure has a lower margin in data coordinates).
    for ax, name, center, top, label in zip(
            axes, ["symmetry", "asymmetry"], [3592, 3670], [154, 62],
            ["(a)  S hotspot", "(b)  A hotspot"]):
        img = source("power_spectrum_and_their_projection_temperature",
                     "determined_projection_" + name)
        assert tuple(img[1][:2]) == (199, 2303)
        title(ax, label + f" at {center} " + r"cm$^{-1}$")
        ax.axvline(center, ls=(0, (2, 2)), color="#677786", lw=1.1)
        for col, mode, color, ls in [((0, 128, 0), "In phase", "#087964", "-"),
                                     ((255, 0, 0), "Out of phase", "#814393", (0, (4, 1.7)))]:
            x, y = trace(img, col, [3200, 4000], [img[1][3], img[1][2]], legend=(.72, .19))
            height = (1248 - y) * (.6 if center == 3592 else .7) / (1248 - top)
            take = (x > 3400) & (x < 3850)
            x, height = x[take], height[take]
            assert .2 < max(height) < .57 and np.max(np.diff(x)) < 5
            ax.plot(x, height, color=color, ls=ls, label=mode, linewidth=1.7)
            rows.extend((center, mode, u, v) for u, v in zip(x, height))
        ax.set(xlim=(3400, 3850), ylim=(0, .6), yticks=[0, .2, .4, .6],
               xticks=[3400, 3500, 3600, 3700, 3800], xlabel=r"Wavenumber (cm$^{-1}$)")
    axes[0].set_ylabel("Spectral density (a.u.)")
    keys = axes[0].get_lines()[1:] + [Line2D([], [], color="#677786", lw=1.1,
                                            ls=(0, (2, 2)), label="Hotspot center")]
    fig.legend(handles=keys, loc="upper center", ncol=3, handlelength=2.4)
    export("stretch_projection", "center_cm1 projection frequency_cm1 intensity_au", rows)
    save(fig, "stretch_projection")


def network():
    contacts = counts()
    with (BASE / "results/coordination.csv").open() as stream:
        classes = list(csv.DictReader(stream))
    fig = plt.figure(figsize=(6.55, 4.93))
    a = fig.add_axes([.094, .602, .405, .317])
    b = fig.add_axes([.625, .602, .34, .317])
    title(a, "(a)  Recovery from 400 K")
    for state, index in [("S", 2), ("A", 3), ("300", 0), ("400", 4)]:
        x, y = contacts["05-21", state]
        if index in (2, 3):
            t = np.arange(.5, 25, 1)
            a.plot(t, [y[abs(x-u) < .5].mean() for u in t], color=colors[index],
                   ls=styles[index], lw=1.55, label=state)
        else:
            a.axhline(y[x >= max(x)-15].mean(), color=colors[index], ls=styles[index],
                      lw=1.35, label=state + " K")
    a.set(xlim=(0, 25), ylim=(194, 232), xlabel="Time (ps)", ylabel="Bonds per 125 waters")
    a.legend(loc="lower center", ncol=2, fontsize=7.6, bbox_to_anchor=(.61, .095),
             columnspacing=.9, handlelength=1.7, handletextpad=.45)
    title(b, "(b)  Two donors, two acceptors")
    b.grid(False)
    b.grid(axis="x", lw=.65, color="#e2e8eb")
    for i, row in enumerate(classes):
        value, lo, hi = [100 * float(row[k]) for k in
                         ["D2A2", "approx_D2A2_low95", "approx_D2A2_high95"]]
        b.errorbar(value, 3-i, xerr=[[value-lo], [hi-value]], color=colors[i], capsize=3,
                   marker=marks[i], markersize=4.5, lw=1.35)
        b.text(value + (.6 if i == 1 else -.6), 3-i, f"{value:.2f}%",
               color=colors[i], weight="bold", va="center", ha="left" if i == 1 else "right")
    b.set(xlim=(45.5, 55.1), ylim=(-.55, 3.55), xlabel="D2A2 population (%)")
    b.set_yticks([3, 2, 1, 0], [row["state"] for row in classes])

    # Display the three original data fields and their common scale as supplied.
    # Tick centers: 150 and 180 degrees at x = 204, 1426 in the first panel.
    # Rows 221 and 1168 correspond to 2.40 and 1.40 angstrom, respectively.
    data = np.asarray(Image.open(BASE / "inputs/HB_2D_density_difference_1x3.png").convert("RGB"))
    assert data.shape == (1339, 4873, 3)
    for i, (start, name) in enumerate(zip([206, 1710, 3214],
                                          ["(c)  S minus A", "(d)  S minus 325 K", "(e)  A minus 325 K"])):
        ax = fig.add_axes([.094 + i*.255, .132, .205, .295])
        ax.set_title(name, loc="left", fontsize=8.6, weight="bold", pad=7)
        ax.imshow(data[221:1166, start:start+1218], extent=(150, 180, 1.4, 2.4),
                  aspect="auto", interpolation="none")
        ax.set_xticks([150, 160, 170, 180])
        ax.set_yticks([1.4, 1.6, 1.8, 2, 2.2, 2.4])
        if i:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("H···O distance (Å)")
    fig.text(.452, .028, "O–H···O angle (degrees)", ha="center")
    bar = fig.add_axes([.841, .132, .017, .295])
    bar.imshow(data[176:1166, 4526:4572], extent=(0, 1, -12, 12), aspect="auto", interpolation="none")
    bar.set_xticks([])
    bar.set_yticks([-12, -6, 0, 6, 12])
    bar.yaxis.tick_right()
    bar.yaxis.set_label_position("right")
    bar.set_ylabel(r"$\Delta p$ ($10^{-3}$ Å$^{-1}$ deg$^{-1}$)", fontsize=7.7)
    save(fig, "network")


def exchange():
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.55, 2.54))
    fig.subplots_adjust(left=.095, right=.972, bottom=.213, top=.827, wspace=.37)
    title(a, "(c)  Motion along bonded O···O pairs")
    with (OUT / "pair_kinetics.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["contacts"] == "bonded"]
    for i, row in enumerate(rows, 1):
        a.plot(np.arange(6, 25, 2), [float(row[f"from_{j}_ps"]) for j in range(5, 25, 2)],
               marker=marks[i], markersize=4, color=colors[i], ls=styles[i], lw=1.3)
    a.set(xlim=(5, 25), ylim=(1.24, 1.4), xticks=[5, 10, 15, 20, 25],
          yticks=[1.24, 1.28, 1.32, 1.36, 1.4], xlabel="Time (ps)",
          ylabel=r"$K_{\rm OO}$ (kJ mol$^{-1}$)")
    title(b, "(d)  Extra lifetime vs 325 K")
    with (BASE / "results/restricted_means.csv").open() as stream:
        gains = list(csv.DictReader(stream))
    cutoffs = [.1, .5, 1., 1.5, 2.5, np.inf]
    x = np.arange(len(cutoffs))
    b.axhline(0, color="#647485", lw=.85)
    for i, state in enumerate(["S", "A"], 2):
        data = [r for r in gains if r["drive"] == state and float(r["cutoff_ps"]) in cutoffs]
        assert [float(r["cutoff_ps"]) for r in data] == cutoffs
        b.bar(x + (i-2.5)*.37, [float(r["gain_fs"]) for r in data],
              width=.32, color=colors[i], label=state)
    b.legend(loc="upper left", handlelength=1, ncol=2, columnspacing=.9, fontsize=8)
    b.set(ylim=(-3, 46), yticks=range(0, 41, 10), xlabel="Integration limit (ps)",
          ylabel="Mean lifetime difference (fs)")
    b.set_xticks(x, ["0.1", "0.5", "1", "1.5", "2.5", r"$\infty$"])
    save(fig, "exchange")


def profiles():
    fig, axes = plt.subplots(2, 2, figsize=(6.55, 4.93))
    fig.subplots_adjust(left=.104, right=.974, top=.84, bottom=.103, wspace=.325, hspace=.70)
    archive = "XAS_XES_NMR_with_different_FWHM"
    preedge = []
    zoom = axes[1, 0].inset_axes([.543, .404, .426, .47])
    zoom.set(xlim=(547.25, 548.10), ylim=(.088, .149),
             xticks=[547.4, 547.9], yticks=[.10, .14])
    zoom.tick_params(labelsize=6.4, pad=1.5, length=2)
    zoom.set_title("Pre-edge", fontsize=7.6, pad=2)
    for spine in zoom.spines.values():
        spine.set_visible(True)
        spine.set_color("#8997a1")
        spine.set_linewidth(.45)
    prefix = "_equilibrium_325K_hotspot_symmetry_asymmetry_"
    specs = [("1H", "NMR"+prefix+"1H_FWHM_05", (15, 31), .22, (16, 30), "(a)  Proton shielding"),
             ("17O", "NMR"+prefix+"17O_FWHM_2", (180, 300), .04, (195, 290), "(b)  Oxygen shielding"),
             ("XAS", "XAS"+prefix+"FWHM_01", (545, 565), .4, (546, 564), "(c)  Oxygen K-edge absorption"),
             ("XES", "XES"+prefix+"FWHM_01", (528, 538), 3.5, (529, 537), "(d)  Oxygen K-edge emission")]
    rows = []
    for j, (kind, name, xr, top, limits, desc) in enumerate(specs):
        frame = source(archive, name)
        a = axes.flat[j]
        title(a, desc)
        for i, col in enumerate([purple, green, (86, 180, 233)], 1):
            x, y = trace(frame, col, xr, (0, top), legend=(.36, .23), tol=8)
            state = ["325 K", "S", "A"][i-1]
            assert .68 < y.max()/top < .90
            rows.extend([kind, state, u, v] for u, v in zip(x, y))
            # The input traces overlap. Do not interpolate a hidden curve across
            # a peak. Keep visible segments in their original plotting order.
            pitch = (xr[1]-xr[0])/(frame[1][1]-frame[1][0])
            gap = np.where(np.diff(x) > 3.1 * pitch)[0] + 1
            assert abs(np.diff(y)[np.diff(x) < 1.1 * pitch]).max() < .045 * top
            if kind == "XAS":
                # Heights on the common plot scale. Do not integrate across hidden traces.
                first = (x >= 547.2) & (x <= 548.2)
                second = (x >= 549) & (x <= 550.1)
                k, h = [np.flatnonzero(m)[np.argmax(y[m])] for m in (first, second)]
                assert max(x[k] - x[k-1], x[k+1] - x[k]) < 1.1 * pitch
                preedge.append([state, x[k], y[k], x[h], y[h], y[k]/y[h]])
                zoom.plot(np.insert(x, gap, np.nan), np.insert(y, gap, np.nan), color=colors[i],
                          ls="-" if i != 2 else (0, (3, 1.2)), lw=1.1)
            a.plot(np.insert(x, gap, np.nan), np.insert(y, gap, np.nan), color=colors[i],
                   ls="-" if i != 2 else (0, (3, 1.2)), lw=1.23, label=state)
        a.set(xlim=limits, ylim=(0, top*.98),
              xlabel="Isotropic shielding (ppm)" if j < 2 else "Photon energy (eV)")
        if j == 0:
            a.set_xticks([16, 19, 22, 25, 28])
        if j == 2:
            a.set_xticks([546, 550, 554, 558, 562])
    for a in axes[0]:
        a.set_ylabel(r"Density (ppm$^{-1}$)")
    for a in axes[1]:
        a.set_ylabel("Intensity (a.u.)")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="upper center", ncol=3, handlelength=2.4)
    export("profiles_325K", "observable state coordinate ordinate", rows)
    export("preedge_325K", "state first_eV first_au main_eV main_au ratio", preedge)
    save(fig, "profiles")


if __name__ == "__main__":
    projected_spectra()
    network()
    exchange()
    profiles()
