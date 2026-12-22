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
from water_controls import export, green, moments, panel, purple, trace


def source(folder, identifier):
    name, = (BASE / "inputs" / folder).glob(f"*{identifier}*.png")
    return panel(name)


def projected_spectra():
    fig, axes = plt.subplots(1, 3, figsize=(6.55, 2.45), sharey=True)
    fig.subplots_adjust(left=.085, right=.978, bottom=.213, top=.71, wspace=.14)
    rows, overlaps = [], []
    # Each source has different margins between the zero tick and the frame.
    for ax, name, center, top, zero, high, label in zip(
            axes, ["projection_equilibrium", "determined_projection_symmetry_",
                   "determined_projection_asymmetry_"],
            [None, 3592, 3670], [63, 154, 62], [1247, 1248, 1248], [.5, .6, .7],
            ["(a)  300 K", "(b)  S hotspot", "(c)  A hotspot"]):
        img = source("power_spectrum_and_their_projection_temperature", name)
        assert tuple(img[1][:2]) == (199, 2303)
        title(ax, label)
        for marker in ([center] if center else [3592, 3670]):
            ax.axvline(marker, ls=(0, (2, 2)), color="#677786", lw=.9)
        for tol in (5, 18, 30):
            pair = []
            for col, mode, color, ls in [((0, 128, 0), "In phase", "#087964", "-"),
                                         ((255, 0, 0), "Out of phase", "#814393", (0, (3, 1.4)))]:
                x, y = trace(img, col, [3200, 4000], [img[1][3], img[1][2]],
                             legend=(.72, .19), tol=tol)
                height = (zero - y) * high / (zero - top)
                take = (x > 3375) & (x < 3875)
                x, height = x[take], height[take]
                assert .2 < max(height) < .57 and np.max(np.diff(x)) < 5
                pair.append((x, height))
                if tol == 18:
                    ax.plot(x, height, color=color, ls=ls, label=mode, linewidth=1.45)
                    rows.extend((center or "", mode, u, v) for u, v in zip(x, height))
            for lo, hi in [(3400, 3850), (3450, 3800)]:
                grid = np.arange(lo, hi + 1)
                densities, maxima = [], []
                for x, y in pair:
                    values = np.maximum(0, np.interp(grid, x, y))
                    densities.append(values / np.trapezoid(values, grid))
                    maxima.append(grid[np.argmax(values)])
                common = np.trapezoid(np.minimum(*densities), grid)
                overlaps.append((center or "300 K", tol, lo, hi, *maxima, common))
        ax.set(xlim=(3400, 3850), ylim=(0, .6), yticks=[0, .2, .4, .6],
               xticks=[3450, 3600, 3750], xlabel=r"Wavenumber (cm$^{-1}$)")
    axes[0].set_ylabel("Spectral density (a.u.)")
    keys = axes[1].get_lines()[1:] + [Line2D([], [], color="#677786", lw=1.1,
                                            ls=(0, (2, 2)), label="Hotspot center")]
    fig.legend(handles=keys, loc="upper center", ncol=3, handlelength=2.4)
    export("stretch_projection", "center_cm1 projection frequency_cm1 intensity_au", rows)
    export("stretch_overlap", "condition tolerance lo_cm1 hi_cm1 in_peak_cm1 out_peak_cm1 overlap",
           overlaps)
    save(fig, "stretch_projection")


def transient_curves(img, tolerance):
    """Digitize the three vibrational components, excluding the legend and ticks."""
    rgb, frame = img
    assert tuple(frame) == (138, 1643, 41, 907)
    left, right, top, bottom = map(int, frame)
    x = np.arange(left + 9, right - 2)
    y = np.arange(top, bottom)
    time = 25 * (x - left) / (right - left)
    energy = 1 + 8 * (bottom - y) / (bottom - top)
    data = rgb[top:bottom, x].astype(np.int16)
    curves = []
    for color in [(229, 30, 16), (0, 0, 0), (0, 0, 255)]:
        mask = np.max(np.abs(data - color), axis=2) <= tolerance
        mask &= ((energy > 1.10) & (energy < 4.96))[:, None]
        if color == (0, 0, 0):
            ticks = np.abs(energy - energy.round()) < .021
            mask &= ~(ticks[:, None] & ((x < left + 18) | (x > right - 18)))
        visible = np.flatnonzero(mask.any(axis=0))
        assert visible[0] == 0 and visible[-1] == len(x) - 1
        assert np.diff(time[visible]).max() < .15
        mid = np.array([np.median(energy[mask[:, j]]) for j in visible])
        curves.append(np.interp(time, time[visible], mid))
    return time, np.array(curves)


def transient():
    with (BASE / "results/kinetics.csv").open() as stream:
        k = {(r["state"], r["group"]): float(r["kJ_per_mol"]) for r in csv.DictReader(stream)}
    fig, axes = plt.subplots(1, 2, figsize=(6.55, 2.45))
    fig.subplots_adjust(left=.085, right=.973, bottom=.21, top=.71, wspace=.23)
    curves, means = [], []
    for i, (state, name) in enumerate([("S", "symmetry"), ("A", "asymmetry")]):
        img = source("mode_projection_KE", "kinetic_energy_hotspot_" + name + "_method-2")
        for tol in (5, 35, 15):
            t, energies = transient_curves(img, tol)
            for start, stop in [(.15, 1), (.2, 1), (.25, 1), (1, 2), (2, 5),
                                (5, 25), (10, 25), (14, 25)]:
                # Exclude the frame itself. No extrapolation near 0 and 25 ps.
                times = np.r_[max(start, t[0]), t[(t > start) & (t < stop)], min(stop, t[-1])]
                s, a, b = [np.trapezoid(np.interp(times, t, e), times) / np.ptp(times)
                           for e in energies]
                excess = np.array([s - k["300 K", "symmetric"], a - k["300 K", "asymmetric"]])
                means.append((state, tol, start, stop, s, a, b, (s-a) * (1-2*i),
                              100 * excess[i] / excess.sum()))
        curves.extend((state, *row) for row in zip(t, *energies))
        ax = axes[i]
        title(ax, ("(f)  S hotspot", "(g)  A hotspot")[i])
        ax.axvspan(2.07, 2.51, color="#f0f3f6")
        for e, label, mode, color, ls in zip(
                energies, ["Symmetric stretch", "Asymmetric stretch", "HOH bend"],
                ["symmetric", "asymmetric", "bend"], [colors[2], colors[3], colors[0]],
                ["-", (0, (3, 1.4)), "-"]):
            take = t <= 2
            ax.plot(t[take], e[take], color=color, lw=1.5, ls=ls, label=label)
            ax.plot([2.15, 2.43], [k[state, mode]]*2, lw=1.6, color=color, ls=ls)
        ax.set(xlim=(0, 2.51), ylim=(1, 4.85), yticks=[1, 2, 3, 4], xlabel="Time (ps)")
        ax.set_xticks([0, .5, 1, 1.5, 2, 2.29], ["0", "0.5", "1", "1.5", "2", "Mean"])
    axes[0].set_ylabel(r"$K$ (kJ mol$^{-1}$)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=3, handlelength=2.4)
    export("mode_transient", "state ps symmetric asymmetric bend", curves)
    export("mode_windows", "state tolerance start_ps end_ps symmetric asymmetric bend "
           "preferred_minus_other preferred_excess_percent", means)
    save(fig, "mode_transient")


def bond_projection():
    """Read the dashed means in the separate reduced-mass projection plots."""
    # Each tuple specifies the y axis column and the first and last labeled
    # tick in meV. The left margin inside each panel is free of the trace.
    panels = {
        "325 K": ("per_dof_325K_equilibrium", [(159, 15.5, 13), (159, 15.5, 13), (1159, 15, 13)]),
        "S": ("per_dof_hotspot_symmetry", [(181, 22.5, 19.5), (181, 13.75, 12.25),
                                           (1189, 14.25, 12.75)]),
        "A": ("hotspot_asymmetry_per_dof", [(181, 22, 19.5), (181, 13.75, 12.25),
                                            (1174, 14, 12.8)]),
    }
    rows = []
    for state, (name, axes) in panels.items():
        file = BASE / "inputs/mode_projection_KE" / f"from_pdf_mode_ke_{name}.png"
        img = np.asarray(Image.open(file).convert("RGB"), dtype=np.int16)
        assert img.shape == (1500, 3000, 3)
        for i, (x, upper, lower) in enumerate(axes):
            y0, y1 = (10, 670) if i == 0 else (770, 1390)
            margin = img[y0:y1, x-9:x-1]
            ticks = np.flatnonzero((margin.max(axis=2) < 60).sum(axis=1) >= 5)
            marks = np.split(ticks, np.flatnonzero(np.diff(ticks) > 1) + 1)
            centers = np.array([group.mean() for group in marks])
            assert len(centers) >= 5 and np.ptp(np.diff(centers)) < 3
            rgb = img[y0:y1, x+3:x+32]
            line = np.flatnonzero(((rgb[:, :, 2] - rgb[:, :, 0]) > 50).sum(axis=1) > 9)
            assert len(line) == 4 and np.ptp(line) == 3
            scale = (lower - upper) / (centers[-1] - centers[0])
            mean = upper + scale * (line.mean() - centers[0])
            rows.append((state, ("OH", "translation", "OO")[i], 0 if state == "325 K" else 5,
                         25, mean, abs(scale)))
    export("bond_projection", "state coordinate start_ps end_ps meV_per_dof meV_per_pixel", rows)


def harmonic_check(img):
    """Pool both covalent arms, hence two times the single-bond 1/2 k term."""
    reference = (BASE / "reference/new_water_spc_fw_equilibrate.inp").read_text()
    bond = reference.split("&BOND\n", 1)[1].split("&END BOND", 1)[0].split()
    assert bond[bond.index("KIND") + 1] == "HARMONIC"
    assert bond[bond.index("K") + 1] == "[kcalmol*angstrom^-2]"
    assert bond[bond.index("R0") + 1] == "[angstrom]"
    k = 4.184 * float(bond[bond.index("K") + 2])
    r0 = float(bond[bond.index("R0") + 2])
    terms = {}
    for state, col in [("Equil.", purple), ("A", (86, 180, 233))]:
        terms[state] = []
        for tol in (0, 1, 2):
            for edge in (-.5, 0, .5):
                x, y = trace(img, col, (.9, 1.15), (0, 20), legend=(.84, .26), tol=tol, edge=edge)
                area, mean, sd = moments(x, y)
                fluct, shift = k * sd**2, k * (mean-r0)**2
                direct = k * np.trapezoid((x-r0)**2 * np.maximum(0, y), x) / area
                np.testing.assert_allclose(direct, fluct + shift, atol=1e-10)
                terms[state].append((tol, edge, fluct, shift))
    data = [(t, e, u, f, a-b, c-d, a-b+c-d)
            for t, e, b, d in terms["Equil."] for u, f, a, c in terms["A"]]
    export("oh_harmonic", "eq_tol eq_edge A_tol A_edge spread_kJ_mol shift_kJ_mol total_kJ_mol",
           data)


def bond_lengths(ax):
    img = source("Configuration", "intramolecular_H_O_distance_density")
    assert tuple(img[1]) == (159, 1643, 41, 905)
    harmonic_check(img)
    results, curves = [], []
    for state, col, i in [("Equil.", purple, 1), ("S", green, 2), ("A", (86, 180, 233), 3)]:
        for tol in (0, 1, 2):
            x, y = trace(img, col, (.9, 1.15), (0, 20), legend=(.84, .26), tol=tol)
            assert 1.02 < x[np.argmax(y)] < 1.04
            gap = np.diff(x).max()
            # S is partly obscured by A. Only use its visible peak, never its moments.
            area = mean = width = ""
            if state != "S":
                assert gap < .002
                area = np.trapezoid(y, x)
                assert abs(area - 1) < .002
                mean = np.trapezoid(x*y, x) / area
                width = np.sqrt(np.trapezoid((x-mean)**2*y, x) / area)
            results.append((state, tol, y.max(), gap, area, mean, width))
            if tol == 1:
                curves.extend((state, u, v) for u, v in zip(x, y))
                if state == "S":
                    ax.plot(x, y, ".", ms=2.4, color=colors[i], label=state, zorder=4)
                else:
                    ax.plot(x, y, ls=styles[i], lw=1.6, color=colors[i], label=state)
    ax.set(xlim=(.92, 1.14), ylim=(0, 17), xticks=[.95, 1., 1.05, 1.1],
           xlabel=r"Covalent O–H length (Å)", ylabel=r"Density (Å$^{-1}$)")
    ax.legend(loc="upper left", handlelength=1.2, handletextpad=.45,
              markerscale=2.0, fontsize=7.6, borderaxespad=.12)
    export("oh_length", "state r_A density_per_A", curves)
    export("oh_width", "state tolerance peak_per_A max_gap_A area mean_A sd_A", results)


def survival_check():
    """Compare visible survival curves directly, without using fitted decay times."""
    data = []
    for name, end in [("initially_existing", 5), ("newly_formed", 4)]:
        img = source("Configuration", name)
        assert tuple(img[1]) == (180, 1643, 41, 891)
        for tol in (0, 2, 5):
            pair = []
            for color in [green, (86, 180, 233)]:
                x, y = trace(img, color, (0, end), (0, 1), legend=(.1, .30), tol=tol)
                assert x[0] < .125 and x[-1] > 2.5
                assert np.max(np.diff(x[(x >= .115) & (x <= 2.51)])) < .004
                pair.append((x, y))
            for lo, hi in [(.125, .5), (.5, 2.5), (.125, 2.5), (.5, 2.)]:
                integrals = []
                for x, y in pair:
                    grid = np.r_[lo, x[(x > lo) & (x < hi)], hi]
                    integrals.append(1000 * np.trapezoid(np.interp(grid, x, y), grid))
                data.append((name, tol, lo, hi, *integrals, integrals[0] - integrals[1]))
    export("survival_trace", "origin tolerance from_ps to_ps A_fs eq325_fs difference_fs", data)


def network():
    with (BASE / "results/coordination.csv").open() as stream:
        classes = list(csv.DictReader(stream))
    fig = plt.figure(figsize=(6.55, 4.93))
    a = fig.add_axes([.094, .602, .405, .317])
    b = fig.add_axes([.625, .602, .34, .317])
    title(a, "(a)  Intramolecular fluctuations")
    bond_lengths(a)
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
    with (BASE / "inputs/continuous_means.csv").open() as stream:
        lifetimes = list(csv.DictReader(stream))
    with (BASE / "inputs/geometry_extrema.csv").open() as stream:
        extrema = list(csv.DictReader(stream))
    with (OUT / "survival_trace.csv").open() as stream:
        trace = next(r for r in csv.DictReader(stream) if r["origin"] == "newly_formed"
                     and float(r["from_ps"]) == .125 and float(r["to_ps"]) == 2.5
                     and float(r["tolerance"]) == 2)
    names = [r["state"] for r in lifetimes]
    assert names == ["300 K", "325 K", "S", "A"]
    times = np.array([[float(r[k]) for k in ("existing_ps", "low95_ps", "high95_ps")]
                      for r in lifetimes]) * 1000
    means = times[:, 0]
    density = {(r["first"], r["second"]): float(r["max_abs"]) for r in extrema}
    formed = {r["state"]: 1000*float(r["formed_ps"]) for r in lifetimes if r["formed_ps"]}
    # Separate tabulations. The plotted partial integral is a lower bound on
    # the full integral of that curve, not a rescaling of the reported means.
    diagnostics = []
    for i, state in enumerate(names):
        area = trace.get({"A": "A_fs", "325 K": "eq325_fs"}.get(state), "")
        ratio = density[state, "300 K"]/density[state, "325 K"] if i >= 2 else ""
        formation = 100*(formed[state]/formed["325 K"]-1) if i else ""
        diagnostics.append([state, means[i]-means[0], 100*(means[i]/means[0]-1),
                            100*(means[i]/means[1]-1), ratio, formation, area,
                            float(area)-formed[state] if area else ""])
    export("background_check", "state existing_delta300_fs existing_delta300_pct "
           "existing_delta325_pct geometry_ratio formed_delta325_pct "
           "curve_partial_fs partial_minus_formed_fs", diagnostics)

    fig = plt.figure(figsize=(6.55, 5.17))
    top = fig.add_axes([.102, .613, .592, .298])
    title(top, "(a)  Bonds present at the time origin")
    top.grid(False)
    top.grid(axis="x", lw=.65, color="#e2e8eb")
    top.set(xlim=(424, 654), ylim=(-.54, 3.54), xticks=[440, 480, 520, 560, 600, 640],
            xlabel="Mean remaining time (fs)")
    top.set_yticks([3, 2, 1, 0], names)
    top.axvline(means[0], color=colors[0], lw=.9, ls=":", zorder=1)
    top.text(1.05, 1.075, "Mean [95% interval] (fs)", transform=top.transAxes,
             fontsize=8.1, weight="bold")
    for i, (mean, low, high) in enumerate(times):
        top.errorbar(mean, 3-i, xerr=[[mean-low], [high-mean]], capsize=3,
                     color=colors[i], marker=marks[i], markersize=4, lw=1.4)
        top.text(1.05, 3-i, f"{mean:.1f}  [{low:.1f}, {high:.1f}]",
                 transform=top.get_yaxis_transform(), va="center", color=colors[i])

    b = fig.add_axes([.102, .11, .355, .298])
    title(b, "(b)  Contact geometry")
    b.grid(False)
    b.grid(axis="x", lw=.65, color="#e2e8eb")
    for j, ((one, two), value) in enumerate(density.items()):
        color = "#6b5488" if two == "A" else colors[names.index(one)]
        b.hlines(4-j, 0, 1000*value, lw=2, color=color)
        b.plot(1000*value, 4-j, marker=marks[names.index(one)] if j else "o",
               markersize=4.2, color=color)
    b.set(xlim=(0, 12.5), ylim=(-.55, 4.55), xticks=[0, 3, 6, 9, 12],
          xlabel=r"Max. $|\Delta p|$ ($10^{-3}$ Å$^{-1}$ deg$^{-1}$)")
    b.set_yticks(range(4, -1, -1), [f"{s} − {ref}" for s, ref in density], fontsize=7.6)

    a = fig.add_axes([.597, .11, .37, .298])
    title(a, "(c)  Bonded O···O motion")
    with (OUT / "pair_kinetics.csv").open() as stream:
        rows = [r for r in csv.DictReader(stream) if r["contacts"] == "bonded"]
    # Geometric selection alone preserves the canonical relative-velocity variance.
    gas_constant = .00831446261815324
    equilibrium = {t: gas_constant*t/2 for t in (300, 325)}
    export("pair_reference", "state observed_kJ_mol reference_K canonical_kJ_mol delta_pct",
           [(r["state"], float(r["mean5_25"]), t, v, 100*(float(r["mean5_25"])/v-1))
            for r in rows for t, v in equilibrium.items()])
    a.axhline(equilibrium[300], color="#535b60", ls="--", lw=.9, zorder=1)
    for i, row in enumerate(rows, 1):
        a.plot(np.arange(6, 25, 2), [float(row[f"from_{j}_ps"]) for j in range(5, 25, 2)],
               marker=marks[i], markersize=4, color=colors[i], ls=styles[i], lw=1.3,
               label=row["state"])
    a.set(xlim=(5, 25), ylim=(1.23, 1.4), xticks=[5, 10, 15, 20, 25],
          yticks=[1.24, 1.28, 1.32, 1.36, 1.4], xlabel="Time (ps)",
          ylabel=r"$K_{\rm OO}$ (kJ mol$^{-1}$)")
    a.legend(loc="upper center", ncol=3, fontsize=7, borderaxespad=.12,
             columnspacing=.9, handlelength=1.45, handletextpad=.45)
    save(fig, "exchange")


def profiles():
    fig, (absorption, area) = plt.subplots(1, 2, figsize=(6.55, 2.8))
    fig.subplots_adjust(left=.091, right=.968, top=.81, bottom=.185, wspace=.43)
    si, small = plt.subplots(1, 3, figsize=(6.55, 2.5))
    si.subplots_adjust(left=.090, right=.977, top=.70, bottom=.21, wspace=.565)
    archive = "XAS_XES_NMR_with_different_FWHM"
    preedge = []
    zoom = absorption.inset_axes([.534, .410, .44, .44])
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
             ("XES", "XES"+prefix+"FWHM_01", (528, 538), 3.5, (529, 537), "(c)  X-ray emission")]
    rows = []
    for j, (kind, name, xr, top, limits, desc) in enumerate(specs):
        frame = source(archive, name)
        a = [small[0], small[1], absorption, small[2]][j]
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
                          ls=(0, (3, 1.2)) if i == 3 else "-", lw=1.1)
            a.plot(np.insert(x, gap, np.nan), np.insert(y, gap, np.nan), color=colors[i],
                   ls=(0, (3, 1.2)) if i == 3 else "-", lw=1.23, label=state)
        a.set(xlim=limits, ylim=(0, top*.98),
              xlabel="Isotropic shielding (ppm)" if j < 2 else "Photon energy (eV)")
        if j == 0:
            a.set_xticks([18, 23, 28])
        if j == 1:
            a.set_xticks([210, 240, 270])
        if j == 2:
            a.set_xticks([546, 550, 554, 558, 562])
        if j == 3:
            a.set_xticks([530, 533, 536])
    small[0].set_ylabel(r"Density (ppm$^{-1}$)")
    small[2].set_ylabel("Intensity (a.u.)")
    si.legend(*small[0].get_legend_handles_labels(), loc="upper center", ncol=3, handlelength=2.4)
    absorption.set_ylabel("Intensity (a.u.)")
    absorption.legend(loc="upper left", handlelength=1.5, columnspacing=.7, borderaxespad=.12,
                      fontsize=7.1, handletextpad=.45)
    title(area, "(d)  Integrated area, A minus S")
    with (OUT / "preedge_bands.csv").open() as stream:
        rows_area = list(csv.DictReader(stream))
    centers = np.arange(4)
    area.axvspan(2.5, 3.48, color="#edf1f4", zorder=-2)
    for dx, width, color, marker in zip([-.22, 0, .22], [.1, .5, .8],
                                        ["#087964", "#814393", "#4a5d71"], ["o", "s", "^"]):
        bands = [r for r in rows_area if float(r["fwhm_eV"]) == width]
        y, lo, hi = np.array([[float(r[k]) for r in bands]
                              for k in ("A_minus_S_pp", "readout_min_pp", "readout_max_pp")])
        area.errorbar(centers+dx, y, yerr=[y-lo, hi-y], color=color, fmt=marker, ms=4.2,
                      elinewidth=1.05, capsize=1.8, label=f"{width:.1f} eV")
    area.axhline(0, color="#435264", lw=.8, zorder=0)
    area.set(xlim=(-.48, 3.48), ylim=(-.26, .12), yticks=[-.2, -.1, 0, .1],
             ylabel="Difference (percentage points)", xlabel="Integration window (eV)")
    area.set_xticks(centers, [f"{float(r['lower_eV']):g}\u2013\n{float(r['upper_eV']):g}"
                              for r in bands], fontsize=7.4)
    area.legend(loc="upper center", ncol=3, fontsize=7, handlelength=1, columnspacing=.7,
                handletextpad=.25, borderaxespad=.12, borderpad=.15)
    export("profiles_325K", "observable state coordinate ordinate", rows)
    export("preedge_325K", "state first_eV first_au main_eV main_au ratio", preedge)
    save(fig, "preedge")
    save(si, "profiles")


if __name__ == "__main__":
    projected_spectra()
    transient()
    bond_projection()
    network()
    survival_check()
    exchange()
    profiles()
