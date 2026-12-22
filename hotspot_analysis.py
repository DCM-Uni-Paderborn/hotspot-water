"""Reproduce the reduced-data analysis and vector graphics from Hongqing Zhao's tables.

Run python3 hotspot_analysis.py [output_directory] with NumPy and Matplotlib.
Rows follow the supplied order here. Never combine the two coordination reductions.
No trajectories, fitted raw time points or individual nuclear shieldings are inferred.
"""
from pathlib import Path
import csv
import sys
from itertools import product

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "results"
out.mkdir(exist_ok=True, parents=True)
states = ["300 K", "325 K", "S", "A"]
R = 0.00831446261815324  # kJ mol^-1 K^-1

# Dec 17: mode_projection_KE/mode_projection_kinetic_energy_table_*.png
# Molar kinetic energies per water. Use the tabulated contrasts, not
# differences of rounded columns or sums of marginal confidence widths.
groups = ["translation", "rotation", "bend", "symmetric", "asymmetric",
          "stretching", "total", "asymmetric_minus_symmetric"]
energy = np.array([
    [3.748312, 3.749958, 1.246825, 1.243936, 1.244663, 2.488599, 11.233694, .000726],
    [4.063373, 4.052625, 1.348633, 1.349505, 1.349093, 2.698598, 12.163229, -.000412],
    [3.740992, 3.754819, 1.257693, 2.102733, 1.898021, 4.000754, 12.754257, -.204713],
    [3.734043, 3.741298, 1.253560, 1.859344, 2.133323, 3.992667, 12.721568, .273979]])
interval = np.array([
    [[3.741353, 3.755445], [3.743479, 3.756357], [1.243493, 1.250053],
     [1.239193, 1.248897], [1.238866, 1.250361], [2.479887, 2.497556],
     [11.222434, 11.244882], [-.005245, .006928]],
    [[4.056830, 4.070163], [4.045687, 4.059632], [1.345474, 1.351839],
     [1.343890, 1.355110], [1.342985, 1.355201], [2.689265, 2.707696],
     [12.149842, 12.176672], [-.007494, .006692]],
    [[3.734763, 3.747384], [3.749012, 3.760549], [1.254928, 1.260596],
     [2.095823, 2.109769], [1.893230, 1.902832], [3.991463, 4.009946],
     [12.738075, 12.770385], [-.212376, -.197095]],
    [[3.727528, 3.740713], [3.734634, 3.747920], [1.250618, 1.256513],
     [1.853030, 1.865621], [2.126898, 2.139742], [3.982079, 4.003245],
     [12.702801, 12.740029], [.266708, .281317]]])
assert np.all((interval[..., 0] < energy) & (interval[..., 1] > energy))
np.testing.assert_allclose(energy[:, :5].sum(1), energy[:, 6], atol=2e-6)
np.testing.assert_allclose(energy[:, 3:5].sum(1), energy[:, 5], atol=1e-6)
np.testing.assert_allclose(energy[:, 4] - energy[:, 3], energy[:, 7], atol=1.1e-6)
temp = 2 * energy[:, :7] / (R * np.array([3, 3, 1, 1, 1, 2, 9]))
rest = 2 * (energy[:, 6] - energy[:, 5]) / (7 * R)
excess = energy[1:] - energy[0]
share = 100 * excess[:, 5] / excess[:, 6]

# Dec 17: *_coordinate_type_per_water_with_CI95.png. Printed values, not bar lengths.
labels = ["D1A1", "D1A2", "D1A3", "D2A1", "D2A2", "D2A3"]
coord = np.array([[.0651, .1132, .0068, .1938, .5398, .0601],
                  [.0888, .1289, .0091, .2153, .4667, .0579],
                  [.0644, .1128, .0066, .1931, .5420, .0600],
                  [.0642, .1127, .0066, .1930, .5424, .0602]])
p = np.column_stack((coord, 1 - coord.sum(1)))
assert np.all(p > 0)
tv = np.abs(p[:, None] - p[None, :]).sum(axis=2) / 2
# Right panels, original width 4640 px. Abscissas relative to column 2320.
# Use the outer ink extents of the D2A2 error-bar caps. Allow ~0.01 percentage
# point for rasterization and cap thickness. No raw-data inference.
grids = [[820.5, 1035.5, 1250.5, 1467, 1681.5, 1896.5, 2111.5],
         [848.5, 1157.5, 1467, 1774.5, 2083.5],
         [1000.5, 1233.5, 1467, 1699.5, 1932.5],
         [839.5, 1048.5, 1257.5, 1467, 1675.5, 1883.5, 2092.5]]
caps = [[900, 2055], [887, 2055], [877, 2048], [881, 2055]]
offset = np.array([np.polyval(np.polyfit(g, (np.arange(len(g)) - len(g)//2)*.001, 1), c)
                   for g, c in zip(grids, caps)])
bounds = p[:, 4, None] + offset

def estimates(name):
    with (Path(__file__).parent / "inputs" / name).open(newline="") as stream:
        rows = list(csv.reader(stream))[1:]
    assert [row[0] for row in rows] == states[1:]
    return np.array([row[1:] for row in rows], dtype=float)


# Only the trajectory-wide counts, survival fits and site statistics omit 300 K.
network = estimates("ensemble_statistics.csv")
counts = network[:, 0].astype(int)
hb = 2 * counts / (125 * 100 * 50001)
np.testing.assert_allclose(hb, [3.467810, 3.583961, 3.586116], atol=5e-7)
early_d2a2 = network[:, 1]
existing, formed = network[:, 2:6], network[:, 6:]
(sites, iso, delta, perp, sd_iso, sd_x, sd_y, o_mean, o_sd, sx, sy, sz,
 n_oxygen, n_abs, n_em) = estimates("site_statistics.csv").T
n_sites = sites.astype(int)
np.testing.assert_allclose(iso - delta / 2, perp, atol=.00051)
np.testing.assert_allclose((sx + sy) / 2, perp, atol=.00051)
np.testing.assert_allclose((sx + sy + sz) / 3, iso, atol=.00051)
np.testing.assert_array_equal(n_sites, 2 * n_oxygen)
assert np.all((n_abs <= 25000) & (n_em <= 25000))


def survival(fit, t):
    w, slow, fast, _ = fit.T[:, :, None]
    return w * np.exp(-t / slow) + (1 - w) * np.exp(-t / fast)


def table(name, header, rows):
    with (out / (name + ".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        for row in rows:
            writer.writerow([round(float(x), 8) if isinstance(x, (float, np.floating))
                             else x for x in row])


for subset in [existing, formed]:
    w, slow, fast, mean = subset.T
    np.testing.assert_allclose(w * slow + (1 - w) * fast, mean, atol=.0011)
s01, s05, s1 = survival(formed, np.array([.1, .5, 1.])).T
# Integrate the fitted curves directly. Vary all printed parameters at their
# rounding limits, not as a substitute for sampling uncertainty.
def restricted(fit, t):
    w, slow, fast = fit[..., :3].T
    return -1000 * (w * slow * np.expm1(-t / slow)
                    + (1 - w) * fast * np.expm1(-t / fast))


rows = []
corners = np.array(list(product([-.0005, .0005], repeat=3)))
for t_end in [.1, .25, .5, 1., 1.5, 2., 2.5, np.inf]:
    means = restricted(formed, t_end)
    limits = np.array([restricted(fit[:3] + corners, t_end) for fit in formed])
    for i, state in enumerate(states[2:], 1):
        gain = means[i] - means[0]
        lo = limits[i].min() - limits[0].max()
        hi = limits[i].max() - limits[0].min()
        assert lo <= gain <= hi
        rows.append([state, t_end, means[0], means[i], gain, lo, hi])
table("restricted_means", ["drive", "cutoff_ps", "eq325_fs", "drive_fs",
                           "gain_fs", "rounding_low_fs", "rounding_high_fs"], rows)

# Tail area is the probability of reaching 0.5 ps times mean additional life.
# Split the product difference symmetrically between these two factors.
tail = restricted(formed, np.inf) - restricted(formed, .5)
extra = tail / s05
reach = (s05 - s05[0]) * (extra + extra[0]) / 2
remain = (extra - extra[0]) * (s05 + s05[0]) / 2
np.testing.assert_allclose(reach + remain, tail - tail[0], atol=1e-10)
w, slow, fast, _ = formed.T
stationary = (w*slow**2 + (1-w)*fast**2) / (w*slow + (1-w)*fast)
means = restricted(formed, np.inf)
scaled_100fs = survival(formed[:1], .1 * means[0] / means)[0]
table("survival_tail", ["state", "survival_at_500fs", "additional_fs", "area_fs",
                        "reach_contrast_fs", "remaining_contrast_fs",
                        "stationary_prediction_ps", "reported_existing_ps",
                        "survival_at_100fs", "uniform_rescaling_at_100fs"],
      zip(states[1:], s05, extra, tail, reach, remain, stationary, existing[:, 3],
          s01, scaled_100fs))

# Full-distribution sensitivity: non-overlapping mass outside displayed bins
# could contribute at most the smaller of the two residual masses.
upper = tv[0] + np.minimum(p[0, -1], p[:, -1])
table("kinetics", ["state", "group", "kJ_per_mol", "low95", "high95"],
      ([s, g, energy[i, j], *interval[i, j]] for i, s in enumerate(states)
       for j, g in enumerate(groups)))
table("heating", ["state", "delta_total_kJ_mol", "relative_to_uniform_increment",
                  "delta_stretch_kJ_mol", "delta_other_kJ_mol"],
      ([s, row[6], row[6] / excess[0, 6], row[5], row[6] - row[5]]
       for s, row in zip(states[1:], excess, strict=True)))
table("coordination", ["state", *labels, "pooled_other", "approx_D2A2_low95",
                       "approx_D2A2_high95", "TV_vs_300", "TV_vs_325"],
      ([s, *p[i], *bounds[i], *tv[i, :2]] for i, s in enumerate(states)))
table("kinetic_scales", ["state", *[g + "_K" for g in groups[:7]], "remaining_seven_K",
                         "stretch_percent_excess_vs_300"],
      ([s, *temp[i], rest[i], (share[i-1] if i else "")] for i, s in enumerate(states)))
table("network", ["state", "observations", "bonds_per_water", "earlier_D2A2_percent",
                  *[f"{a}_{b}" for a in ["existing", "formed"] for b in
                    ["slow_fraction", "slow_ps", "fast_ps", "mean_ps"]],
                  "formed_S_100fs", "formed_S_500fs", "formed_S_1ps", "n_protons",
                  "iso_ppm", "anisotropy_ppm", "perp_ppm"],
      ([s, counts[i], hb[i], early_d2a2[i], *existing[i], *formed[i],
        s01[i], s05[i], s1[i], n_sites[i], iso[i], delta[i], perp[i]]
       for i, s in enumerate(states[1:])))
print("T scales and remainder\n", np.c_[temp, rest].round(2))
print("Excess fraction (%)", share, "D2A2 intervals (%)\n", bounds * 100)
print("TV (%)\n", tv * 100, "upper if unpooled", upper[1:] * 100)
print("New bond survival and conditional S(1 ps)/S(0.1 ps)\n", np.c_[s01, s05, s1, s1/s01])
print("Percent change in existing and newly formed")
for subset in [existing, formed]:
    print((subset[1:, 3] / subset[0, 3] - 1) * 100)

# Conditional population-only bound. Treat the seven probabilities as
# representative of the shielding subsamples. Not a statistical interval.
sd_cap = np.array([sd_iso, (sd_x + sd_y) / 2])
shield = np.array([iso, perp])
rounding = np.array([.00005]*6 + [.0003])
comparisons = [(0, 1), (0, 2), (1, 2)]
bound_rows = []
for i, j in comparisons:
    ref, alt = p[i+1], p[j+1]
    distance = np.linalg.norm((alt-ref)/np.sqrt(ref))
    rounded_cap = np.linalg.norm((np.abs(alt-ref)+2*rounding)/np.sqrt(ref-rounding))
    for k, kind in enumerate(["iso", "perp"]):
        bound_rows.append([states[i+1], states[j+1], kind, sd_cap[k, i], distance,
                           shield[k, j]-shield[k, i], distance*sd_cap[k, i],
                           (sd_cap[k, i]+.0005)*rounded_cap])
table("shielding_bounds", ["reference", "other", "quantity", "sd_cap_ppm", "D",
                           "difference_ppm", "bound_ppm", "rounding_cap_ppm"], bound_rows)
table("shielding", ["state", "n_protons", "isotropic_ppm", "anisotropy_ppm",
                    "perpendicular_ppm", "s_iso_ppm", "s_x_ppm", "s_y_ppm",
                    "x_ppm", "y_ppm", "z_ppm", "n_O", "n_XAS", "n_XES"],
      zip(states[1:], n_sites, iso, delta, perp, sd_iso, sd_x, sd_y, sx, sy, sz,
          n_oxygen.astype(int), n_abs.astype(int), n_em.astype(int)))


# Publication-size vector plots. The markers, not just color, identify each condition.
mpl.rcParams.update({
    "font.size": 8.2, "font.family": "DejaVu Sans", "axes.linewidth": .65,
    "axes.spines.right": False, "axes.spines.top": False, "pdf.fonttype": 42,
    "mathtext.default": "regular", "lines.solid_capstyle": "round",
    "axes.labelpad": 3, "xtick.major.size": 3, "ytick.major.size": 3,
    "axes.edgecolor": "#435264", "axes.labelcolor": "#182b3b", "text.color": "#182b3b",
    "xtick.color": "#23394b", "ytick.color": "#23394b", "legend.frameon": False})
colors = ["#147550", "#526479", "#c64917", "#2657ad"]
markers = ["o", "s", "^", "D"]
styles = ["-", "-", "-", (0, (3, 2))]
keys = ["300 K", "325 K", "S  3592 cm$^{-1}$", "A  3670 cm$^{-1}$"]


def key(fig, ids, curves=False):
    handles = [Line2D([], [], lw=1.6, marker=markers[i] if not curves else None,
                      markersize=5, label=keys[i], color=colors[i],
                      linestyle=styles[i] if curves else "none") for i in ids]
    fig.legend(handles=handles, loc="upper center", ncol=len(ids), bbox_to_anchor=(.5, 1),
               handlelength=2 if curves else .9, columnspacing=2, handletextpad=.5)


def panel(ax, title, direction="y"):
    ax.grid(which="major", axis=direction, color="#e2e8eb", lw=.65)
    ax.set_axisbelow(True)
    ax.set_title(title, fontsize=9.0, pad=8, loc="left", weight="bold")


def save(fig, stem):
    fig.savefig(out / (stem + ".pdf"), metadata={"CreationDate": None})
    plt.close(fig)


fig, (a, b) = plt.subplots(1, 2, figsize=(6.55, 2.73), width_ratios=[1.78, 1])
fig.subplots_adjust(left=.095, right=.972, top=.744, bottom=.185, wspace=.28)
key(fig, range(4))
panel(a, "(d)  Kinetic energy by mode")
x = np.arange(6)
idx = [0, 1, 2, 3, 4, 6]
for i in range(4):
    y = temp[i, idx]
    lim = 2 * interval[i, idx] / (R * np.array([3, 3, 1, 1, 1, 9])[:, None])
    a.errorbar(x + (i-1.5)*.181, y, yerr=np.abs(lim.T-y), fmt=markers[i], ms=4.2,
               lw=1.05, color=colors[i], capsize=1.65)
a.set(ylim=(277, 535), yticks=[300, 350, 400, 450, 500], xlim=(-.55, 5.55),
      ylabel="Kinetic scale (K)")
a.set_xticks(x, ["Transl.", "Rot.", "Bend", "Sym.\nstretch", "Asym.\nstretch", "All"])
a.axvline(4.5, lw=.7, color="#a8bac2")
panel(b, "(e)  Stretch imbalance", "x")
b.axvline(0, color="#8696a3", lw=.85)
for i in range(4):
    val = energy[i, 7]
    b.plot([0, val], [3-i]*2, lw=2, color=colors[i])
    b.errorbar(val, 3-i, xerr=np.abs(interval[i, 7, :, None]-val), fmt=markers[i],
               ms=4.0, lw=1, color=colors[i], capsize=3)
    if i > 1:
        b.text(val, 3-i+.22, f"{val:+.3f}".replace("-", "\u2212"), color=colors[i],
               ha="center", weight="bold", fontsize=7.6)
b.set(ylim=(-.46, 3.48), xlim=(-.337, .39), xticks=[-.2, 0, .2],
      xlabel=r"$K_{\rm asym}-K_{\rm sym}$ (kJ mol$^{-1}$)")
b.set_yticks(range(4), states[::-1])
save(fig, "energy")

fig, axes = plt.subplots(1, 2, figsize=(6.55, 2.98))
fig.subplots_adjust(left=.093, right=.97, top=.758, bottom=.185, wspace=.28)
key(fig, [1, 2, 3])
for ax, idx, heading, limits in [
        (axes[0], [1], "(a)  Uniform heating", (-8, 3.2)),
        (axes[1], [2, 3], "(b)  Selective excitation", (-.14, .30))]:
    panel(ax, heading, "x")
    ax.axvline(0, color="#8195a3", lw=.85)
    for i in idx:
        y = np.arange(7)[::-1] + (0 if i == 1 else (2.5-i)*.37)
        dx = 100 * (p[i]-p[0])
        ax.hlines(y, 0, dx, color=colors[i], lw=1.35)
        ax.scatter(dx, y, marker=markers[i], color=colors[i], s=12, zorder=4)
    ax.set(ylim=(-.6, 6.6), xlim=limits, xlabel="Change from 300 K (percentage points)")
    ax.set_yticks(range(7), [*labels, "Other"][::-1])
save(fig, "coordination")

fig, axes = plt.subplots(1, 2, figsize=(6.55, 2.76))
fig.subplots_adjust(left=.087, right=.976, top=.733, bottom=.196, wspace=.24)
key(fig, [1, 2, 3], curves=True)
t = np.linspace(0, 2.5, 1001)
for ax, fit, title, xmax in zip(axes, [existing, formed],
                               ["(a)  Existing bonds", "(b)  Newly formed"], [2.5, 1.5]):
    panel(ax, title)
    for i, trace in enumerate(survival(fit, t), start=1):
        ax.plot(t, trace, color=colors[i], ls=styles[i], lw=1.65)
    ax.set_yscale("log")
    ax.set(xlim=(0, xmax), ylim=(.01, 1.05), xlabel="Time (ps)",
           xticks=np.arange(0, xmax+.1, .5))
    ax.set_yticks([.01, .1, 1.], ["0.01", "0.1", "1"])
    ax.minorticks_off()
axes[0].set_ylabel("Continuous survival")
axes[0].set_xticks([0, .5, 1, 1.5, 2, 2.5])
axes[1].set_xticks([0, .25, .50, .75, 1, 1.25, 1.5])
for ax, fit in zip(axes, [existing, formed]):
    ax.text(.96, .97, "Mean survival time", transform=ax.transAxes,
            ha="right", va="top", fontsize=7.7)
    for i, duration in enumerate(fit[:, 3], start=1):
        ax.text(.96, .97-i*.114, f"{states[i]}   {duration:.3f} ps", transform=ax.transAxes,
                ha="right", va="top", color=colors[i], weight="bold", fontsize=7.4)
save(fig, "persistence")

# A uniform time stretch of the control matches the mean but not the curve.
fig, (a, b) = plt.subplots(1, 2, figsize=(6.55, 2.85))
fig.subplots_adjust(left=.093, right=.97, top=.748, bottom=.185, wspace=.34)
panel(a, "(c)  Survival relative to 325 K")
panel(b, "(d)  Lifetime gain beyond cutoff")
t = np.geomspace(.005, 2.5, 800)
cut = np.linspace(0, 2.5, 501)
contrast = survival(formed, t)
tails = means[:, None] - restricted(formed, cut[:, None]).T
for i in [1, 2]:
    scale = means[i] / means[0]
    null = survival(formed[:1], t / scale)[0]
    null_tail = means[i] - scale * restricted(formed[:1], cut / scale)
    np.testing.assert_allclose(tails[i, 100], tail[i], atol=1e-8)
    for ax, x, fitted, model in [
            (a, t, 100 * (contrast[i]-contrast[0]), 100 * (null-contrast[0])),
            (b, cut, tails[i]-tails[0], null_tail-tails[0])]:
        ax.plot(x, model, color=colors[1], lw=1.5, ls=(0, (1.3, 1.25)), zorder=2)
        ax.plot(x, fitted, color=colors[i+1], lw=1.65, ls=styles[i+1], zorder=3)
    print(states[i+1], "uniform and fitted gains after 0.5 ps (fs)",
          np.round([null_tail[100]-tails[0, 100], tails[i, 100]-tails[0, 100]], 3))
a.axhline(0, color="#435264", lw=.65)
a.axvline(.1, color="#98a7b3", lw=.75)
a.set(xscale="log", xlim=(.005, 2.5), ylim=(-1.5, 5.5), yticks=[-1, 0, 1, 2, 3, 4, 5],
      xlabel="Time since formation (ps)", ylabel="Difference (percentage points)")
a.set_xticks([.01, .03, .1, .3, 1, 2.5], ["0.01", "0.03", "0.1", "0.3", "1", "2.5"])
b.axvline(.5, color="#98a7b3", lw=.75)
b.set(xlim=(0, 2.5), ylim=(0, 45), yticks=[0, 10, 20, 30, 40],
      xlabel="Cutoff (ps)", ylabel="Excess area (fs)")
fig.legend(handles=[a.lines[1], a.lines[3], a.lines[0]],
           labels=["S", "A", "325 K rescaled to each driven mean"],
           loc="upper center", ncol=3, handlelength=2.3, handletextpad=.5)
save(fig, "survival_shape")

# Unbroadened site statistics from 23 October (oxygen) and 14/17 November (protons).
table("isotropic_widths", ["state", "H_mean_ppm", "H_sd_ppm", "O_mean_ppm", "O_sd_ppm"],
      zip(states[1:], iso, sd_iso, o_mean, o_sd))
fig, (a, b) = plt.subplots(1, 2, figsize=(6.55, 2.53), width_ratios=[.85, 1.15])
fig.subplots_adjust(left=.10, right=.974, top=.81, bottom=.207, wspace=.44)
panel(a, "(a)  Proton shielding")
for i in range(1, 4):
    y = perp[i-1]
    a.plot(i, y, marker=markers[i], ms=5, color=colors[i])
    a.text(i, y+.05, f"{y:.3f}", ha="center", color=colors[i], fontsize=7.8, weight="bold")
a.set(ylim=(15.05, 15.88), xlim=(.4, 3.6), ylabel=r"Mean $\sigma_{\perp}$ (ppm)")
a.set_xticks([1, 2, 3], states[1:])
panel(b, "(b)  Isotropic shielding width")
for i in [2, 3]:
    for j, width in enumerate([sd_iso, o_sd]):
        x = j + (i-2.5)*.265
        gain = 100*(width[i-1]/width[0]-1)
        b.bar(x, gain, width=.219, color=colors[i], label=states[i] if j==0 else None)
        b.text(x, gain+.32, f"{gain:.1f}", ha="center", fontsize=7.8, color=colors[i],
               weight="bold")
b.set(xlim=(-.48, 1.48), ylim=(0, 10.6), ylabel="Increase over 325 K (%)")
b.set_xticks([0, 1], [r"$^1$H", r"$^{17}$O"])
b.legend(loc="upper left", ncol=2, handlelength=1, columnspacing=1.1)
save(fig, "shielding")

# Distinct graphical abstract. A central double donor/double acceptor is a
# connectivity schematic, not a reconstruction of any individual trajectory.
fig = plt.figure(figsize=(3.25, 1.75))
a = fig.add_axes([0, 0, 1, 1], xlim=(0, 3.25), ylim=(0, 1.75), aspect="equal")
a.axis("off")
teal, hot, dark = "#006c68", "#c54217", "#19314d"


def atom(r, radius, fill, edge):
    a.add_patch(plt.Circle(r, radius, facecolor=fill, edgecolor=edge, lw=.9, zorder=4))


def water(r, angles, excited=False):
    r = np.array(r)
    for deg in angles:
        v = np.array([np.cos(np.deg2rad(deg)), np.sin(np.deg2rad(deg))])
        q = r + .225 * v
        a.plot(*np.column_stack((r, q)), lw=3, color=hot if excited else teal, zorder=3)
        atom(q, .051, "white", hot if excited else teal)
    atom(r, .098, hot if excited else teal, "white")


center = np.array([.82, .86])
for angle, pair in [(52, [76, -28]), (-52, [28, -76]), (128, [-52, -156]), (232, [52, 156])]:
    unit = np.array([np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))])
    pos = center + .685*unit
    a.plot(*np.column_stack((center, pos)), color=teal, lw=1.15, dashes=(2, 1.35))
    water(pos, pair)
water(center, [-52, 52], True)
for sign in [1, -1]:
    u = np.linspace(.035, .335, 100)
    a.plot(.9+u, .86+sign*(.028+u*.44+.024*np.sin(59*u)), lw=.87, color=hot)
a.text(1.64, 1.58, "Kinetic scales", color=dark, fontsize=8)
a.text(1.64, 1.36, "OH stretches", color=hot, weight="bold", fontsize=9.5)
a.text(1.64, 1.10, "480 K", color=hot, weight="bold", fontsize=16)
a.text(1.64, .79, "Other modes", color=dark, weight="bold", fontsize=9.5)
a.text(1.64, .49, "300 K", color=dark, weight="bold", fontsize=16)
a.text(1.64, .175, "54% two-in, two-out", color=teal, weight="bold", fontsize=8.2)
save(fig, "toc")
