"""Regression checks for the paper and supporting figures, run from this directory."""
import csv
from pathlib import Path

import numpy as np

results = Path("results")
controls = Path("control_results")


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


for folder, figures in [(results, "energy coordination persistence survival_shape shielding toc"),
                        (controls, "stretch_projection mode_transient network exchange profiles preedge preparation "
                                   "existing_survival pair_motion libration spectroscopy")]:
    for figure in figures.split():
        pdf = folder / (figure + ".pdf")
        assert pdf.read_bytes().startswith(b"%PDF-") and pdf.stat().st_size > 3000, pdf

overlaps = rows(controls / "stretch_overlap.csv")
assert len(overlaps) == 18
for r in overlaps:
    center = r["condition"]
    if center == "300 K":
        assert [int(r[k]) for k in ("in_peak_cm1", "out_peak_cm1")] == [3592, 3670]
    reference = {"300 K": .365, "3592": .529, "3670": .538}[center]
    assert abs(float(r["overlap"]) - reference) < .007

lengths = rows(controls / "oh_width.csv")
assert len(lengths) == 9
for r in lengths:
    if r["state"] == "S":
        assert not r["sd_A"] and not r["area"]
    else:
        width = .02624 if r["state"] == "Equil." else .03138
        assert abs(float(r["sd_A"]) - width) < .00002
        assert abs(float(r["mean_A"]) - 1.031) < .001
    expected_peak = {"Equil.": 15.2, "S": 12.7, "A": 12.8}[r["state"]]
    assert abs(float(r["peak_per_A"]) - expected_peak) < .05

harmonic = rows(controls / "oh_harmonic.csv")
assert len(harmonic) == 81
nominal, = [r for r in harmonic if r["eq_tol"] == r["A_tol"] == "1"
            and float(r["eq_edge"]) == float(r["A_edge"]) == 0]
np.testing.assert_allclose([float(nominal[k+"_kJ_mol"]) for k in ("spread", "shift", "total")],
                           [1.311, .113, 1.424], atol=.002)
assert min(float(r["spread_kJ_mol"]) / float(r["total_kJ_mol"]) for r in harmonic) > .90

scales = rows(results / "kinetic_scales.csv")
np.testing.assert_allclose([float(r["total_K"]) for r in scales], [300.25, 325.09, 340.89, 340.01],
                           atol=.01)
k = {(r["state"], r["group"]): float(r["kJ_per_mol"]) for r in rows(results / "kinetics.csv")}
heating = rows(results / "heating.csv")
assert [r["state"] for r in heating] == ["325 K", "S", "A"]
for r, ratio in zip(heating, (1., 1.636, 1.601), strict=True):
    delta = k[r["state"], "total"] - k["300 K", "total"]
    np.testing.assert_allclose(float(r["delta_total_kJ_mol"]), delta)
    np.testing.assert_allclose(float(r["relative_to_uniform_increment"]), ratio, atol=.0005)
windows = rows(controls / "mode_windows.csv")
assert len(windows) == 48
for state, preferred, share, excess, early, late in [
        ("S", "symmetric", 52.56, 56.79, .59, .205),
        ("A", "asymmetric", 53.43, 59.08, .58, .274)]:
    total = k[state, "stretching"]
    assert 47.9 < 100 * (total / k["325 K", "stretching"] - 1) < 48.3
    preferred_delta = k[state, preferred] - k["300 K", preferred]
    np.testing.assert_allclose(100 * k[state, preferred] / total, share, atol=.01)
    np.testing.assert_allclose(100 * preferred_delta / (total-k["300 K", "stretching"]),
                               excess, atol=.01)
    selected = [r for r in windows if r["state"] == state]
    for tol in (5, 15, 35):
        samples = {float(r["start_ps"]): r for r in selected if int(r["tolerance"]) == tol}
        loss = {m: float(samples[.15][m]) - float(samples[5][m])
                for m in ("symmetric", "asymmetric", "bend")}
        assert 1.21 < loss["symmetric"] + loss["asymmetric"] < 1.23
        assert abs(loss["bend"]) < .02
    for r in selected:
        start = float(r["start_ps"])
        gap = float(r["preferred_minus_other"])
        assert 1.23 < float(r["bend"]) < 1.28
        if start == .15:
            assert abs(gap-early) < .005
        if start < 1:
            assert gap > .44
        if start >= 5:
            assert abs(gap-late) < .015
        if start == 5:
            for mode in ("symmetric", "asymmetric", "bend"):
                assert abs(float(r[mode]) - k[state, mode]) < .004
            assert abs(float(r["preferred_excess_percent"]) - excess) < .05

check = {(r["state"], r["coordinate"]): float(r["meV_per_dof"])
         for r in rows(controls / "bond_projection.csv")}
for state, expected in [("325 K", [14., 14., 14.]), ("S", [20.7, 12.9, 13.3]),
                        ("A", [20.7, 12.9, 13.3])]:
    np.testing.assert_allclose([check[state, j] for j in ("OH", "translation", "OO")],
                               expected, atol=.05)
    assert abs(check[state, "OH"] - k[state, "stretching"]/(2*.0964853)) < .04

coordination = rows(results / "coordination.csv")
np.testing.assert_allclose([float(r["D2A2"]) for r in coordination], [.5398, .4667, .542, .5424])
assert max(float(r["TV_vs_300"]) for r in coordination[2:]) < .003

# Independently integrate the printed fit parameters with numerical quadrature.
fits = rows(results / "network.csv")
assert [r["state"] for r in fits] == ["325 K", "S", "A"]


def integrate(row, t, origin="formed"):
    w = float(row[origin + "_slow_fraction"])
    slow, fast = float(row[origin + "_slow_ps"]), float(row[origin + "_fast_ps"])
    x = np.linspace(0, min(t, 30.), 100001)
    return 1000 * np.trapezoid(w * np.exp(-x / slow) + (1 - w) * np.exp(-x / fast), x)


gains = rows(results / "restricted_means.csv")
for drive, fit in zip(["S", "A"], fits[1:]):
    data = {float(r["cutoff_ps"]): r for r in gains if r["drive"] == drive}
    for cutoff, record in data.items():
        value = integrate(fit, cutoff) - integrate(fits[0], cutoff)
        np.testing.assert_allclose(value, float(record["gain_fs"]), atol=1e-4)
    full, early = data[np.inf], data[.5]
    assert 1 - float(early["rounding_high_fs"]) / float(full["rounding_low_fs"]) > .78
    assert 41.9 < float(full["gain_fs"]) < 42.4

traces = rows(controls / "survival_trace.csv")
summary = rows(Path("inputs/continuous_means.csv"))
assert [r["state"] for r in summary] == ["300 K", "325 K", "S", "A"]
assert not summary[0]["formed_ps"]
for r in summary:
    assert float(r["low95_ps"]) < float(r["existing_ps"]) < float(r["high95_ps"])

delays = rows(controls / "existing_delays.csv")
assert len(delays) == 10
for source, expected in zip(summary[2:], [[.8, .9, 1.2, 1.5, 1.7], [2.2, 2.5, 3.0, 3.5, 3.9]]):
    observed = [r for r in delays if r["state"] == source["state"]]
    assert [float(r["survival_pct"]) for r in observed] == [30, 20, 10, 5, 2.5]
    assert [round(float(r["delay_pct"]), 1) for r in observed] == expected
    scale = float(source["existing_ps"]) / float(summary[0]["existing_ps"])
    for r in observed:
        ref, driven = float(r["ref_ps"]), float(r["driven_ps"])
        np.testing.assert_allclose(float(r["delay_pct"]), 100*(driven/ref-1), atol=2e-5)
        np.testing.assert_allclose(float(r["residual_fs"]), 1000*(driven-scale*ref), atol=.0002)
        assert float(r["low_pct"]) <= float(r["delay_pct"]) <= float(r["high_pct"])
        assert float(r["low_fs"]) <= float(r["residual_fs"]) <= float(r["high_fs"])
    five = observed[3]
    assert round(float(five["delay_fs"])) == (31 if source["state"] == "S" else 75)
    assert (float(five["low_fs"]) < 0 < float(five["high_fs"])) == (source["state"] == "S")
tails = rows(controls / "existing_tail.csv")
assert [r["state"] for r in tails] == [r["state"] for r in summary]
assert [round(float(r["conditional_fs"])) for r in tails] == [666, 526, 674, 684]
for r in tails:
    np.testing.assert_allclose(float(r["conditional_fs"])*float(r["survival_1ps"]),
                               float(r["area_fs"]), atol=.00005)

geometry = rows(Path("inputs/geometry_extrema.csv"))
assert [(r["first"], r["second"]) for r in geometry] == [
    ("S", "A"), ("S", "300 K"), ("A", "300 K"), ("S", "325 K"), ("A", "325 K")]
for r in geometry:
    assert float(r["max_abs"]) == max(-float(r["minimum"]), float(r["maximum"]))
background = rows(controls / "background_check.csv")
assert [r["state"] for r in background] == [r["state"] for r in summary]
for field, expected in [("existing_delta300_fs", [7.706, 17.684]),
                        ("existing_delta300_pct", [1.248, 2.863]),
                        ("existing_delta325_pct", [40.924, 43.172]),
                        ("formed_delta325_pct", [6.513, 18.811]),
                        ("geometry_ratio", [.169, .132])]:
    np.testing.assert_allclose([float(r[field]) for r in background[2:]], expected, atol=.0005)
# A nonnegative survival curve cannot yield these smaller means by
# extrapolating its tail differently. Test all three extraction tolerances.
for i, key, margin in [(1, "eq325_fs", 15), (3, "A_fs", 34)]:
    direct = [float(r[key]) for r in traces if r["origin"] == "newly_formed"
              and float(r["from_ps"]) == .125 and float(r["to_ps"]) == 2.5]
    assert len(direct) == 3 and min(direct) - 1000*float(summary[i]["formed_ps"]) > margin
    assert float(background[i]["partial_minus_formed_fs"]) > margin
tails = rows(results / "survival_tail.csv")
assert len(tails) == len(fits)
for fit, tail in zip(fits, tails):
    assert fit["state"] == tail["state"]
    t = np.linspace(0, 30, 300001)
    w, s, f = [float(fit["formed_"+k]) for k in ("slow_fraction", "slow_ps", "fast_ps")]
    curve = w*np.exp(-t/s) + (1-w)*np.exp(-t/f)
    i = np.searchsorted(t, .5)
    area = np.trapezoid(curve[i:], t[i:]) * 1000
    np.testing.assert_allclose(float(tail["additional_fs"]), area/curve[i], atol=1e-4)
    prediction = np.trapezoid(t * curve, t) / np.trapezoid(curve, t)
    np.testing.assert_allclose(float(tail["stationary_prediction_ps"]), prediction, atol=1e-6)
    np.testing.assert_allclose(float(tail["reach_contrast_fs"])+float(tail["remaining_contrast_fs"]),
                               area-float(tails[0]["area_fs"]), atol=1e-5)
    assert float(tail["stationary_prediction_ps"]) < float(fit["existing_mean_ps"])
    assert .35 < float(tail["survival_at_100fs"]) < .354
    expected = .3516 if fit["state"] == "325 K" else .391
    assert abs(float(tail["uniform_rescaling_at_100fs"]) - expected) < .0005
assert len(traces) == 24
for r in traces:
    if float(r["to_ps"]) != 2.5:
        continue
    onset = float(r["from_ps"])
    delta = float(r["difference_fs"])
    origin = "formed" if r["origin"] == "newly_formed" else "existing"
    fitted = [integrate(fit, 2.5, origin) - integrate(fit, onset, origin) for fit in fits]
    if origin == "formed":
        assert abs(delta - (fitted[2] - fitted[0])) < 1.
        assert abs(delta - {0.125: 41., 0.5: 32.6}[onset]) < .06
    elif onset == .125:
        assert round(delta) == 155 and round(fitted[2] - fitted[0]) == 158

pairs = rows(controls / "pair_kinetics.csv")
bonded = {r["state"]: float(r["mean5_25"]) for r in pairs if r["contacts"] == "bonded"}
reference = {(r["state"], int(r["reference_K"])): r
             for r in rows(controls / "pair_reference.csv")}
assert len(reference) == 6 and "300 K" not in bonded
for state, temp, percent in [("325 K", 325, .5), ("S", 300, 3.), ("A", 300, 3.3)]:
    record = reference[state, temp]
    np.testing.assert_allclose(float(record["observed_kJ_mol"]), bonded[state])
    np.testing.assert_allclose(float(record["canonical_kJ_mol"]), 8.314462618*temp/2000)
    assert round(float(record["delta_pct"]), 1) == percent
for drive in ("S", "A"):
    assert .945 < bonded[drive] / bonded["325 K"] < .95
for category in ("bonded", "nonbonded"):
    series = {r["state"]: np.array([float(r[f"from_{i}_ps"]) for i in range(5, 25, 2)])
              for r in pairs if r["contacts"] == category}
    for drive in ("S", "A"):
        assert (series[drive] < series["325 K"]).all()

corr = np.genfromtxt(controls / "libration_pairs.csv", delimiter=",", names=True)
assert len(corr) == 7
for band, expected in [("delta_area_pct", [.81, .53]), ("delta_core_pct", [.85, .55])]:
    np.testing.assert_allclose([np.corrcoef(corr[band], corr[k])[0, 1]
                                for k in ("delta_lograte_pct", "delta_common_pct")],
                               expected, atol=.005)
perp, = [r for r in rows(results / "shielding_bounds.csv")
         if r["reference"] == "S" and r["other"] == "A" and r["quantity"] == "perp"]
assert float(perp["rounding_cap_ppm"]) < .024
np.testing.assert_allclose(float(perp["difference_ppm"]), -.133)
site = rows(results / "shielding.csv")
np.testing.assert_allclose([float(site[2][k])-float(site[1][k])
                            for k in ("x_ppm", "y_ppm", "z_ppm")], [-.115, -.152, .059])
first = rows(controls / "preedge_325K.csv")
assert [r["state"] for r in first] == ["325 K", "S", "A"]
np.testing.assert_allclose([float(r["ratio"]) for r in first], [.404, .370, .383], atol=.0005)
eq, s, a = [float(r["first_au"]) for r in first]
assert s < a < eq and .03 < a/s - 1 < .035
cutoffs = rows(controls / "preedge_cutoffs.csv")
bands = rows(controls / "preedge_bands.csv")
assert len(bands) == 12
assert len(cutoffs) == 183
aux = rows(controls / "preedge_auxiliary.csv")
for width, contrast in [(.1, 3.7), (.5, 1.3), (.8, .2)]:
    s, a = [r for r in aux if float(r["fwhm_eV"]) == width]
    assert (s["state"], a["state"]) == ("S", "A")
    assert float(a["low_fraction"]) < float(s["low_fraction"])
    values = {float(r["upper_eV"]): r for r in cutoffs if float(r["fwhm_eV"]) == width}
    regions = [r for r in bands if float(r["fwhm_eV"]) == width]
    np.testing.assert_allclose([float(r["lower_eV"]) for r in regions], [545, 547.2, 548.2, 545])
    np.testing.assert_allclose([float(r["upper_eV"]) for r in regions], [547.2, 548.2, 548.5, 548.5])
    for key in ("S_fraction", "A_fraction", "A_minus_S_pp"):
        total = sum(float(r[key]) for r in regions[:3])
        np.testing.assert_allclose(total, float(regions[-1][key]), atol=2e-7)
        np.testing.assert_allclose(total, float(values[548.5][key]), atol=2e-7)
    peak = regions[1]
    lo, hi = float(peak["readout_min_pp"]), float(peak["readout_max_pp"])
    assert lo <= float(peak["A_minus_S_pp"]) <= hi
    assert (lo > 0 if width == .1 else hi < 0 if width == .8 else lo < 0 < hi)
    assert all(float(regions[j]["readout_max_pp"]) < 0 for j in (0, 2, 3))
    for r in (s, a):
        np.testing.assert_allclose(float(r["low_fraction"]),
                                   float(values[548.5][r["state"]+"_fraction"]))
    for edge in np.linspace(548.2, 548.8, 61).round(2):
        row = values[edge]
        low, high = float(row["readout_min_pp"]), float(row["readout_max_pp"])
        assert low <= float(row["A_minus_S_pp"]) <= high < 0
        np.testing.assert_allclose(100 * (float(row["A_fraction"]) - float(row["S_fraction"])),
                                   float(row["A_minus_S_pp"]), atol=1.1e-5)
    np.testing.assert_allclose(100 * (float(a["peak_per_eV"])/float(s["peak_per_eV"]) - 1),
                               contrast, atol=.05)
resolution = rows(controls / "spectral_resolution.csv")
emission = [float(r["fraction"]) * 100 for r in resolution
            if r["signal"] == "XES" and float(r["fwhm_eV"]) == .1]
np.testing.assert_allclose(emission, [33.47, 33.38, 33.33], atol=.005)
for kind, limit in [("XAS", 1.), ("XES", .15)]:
    changes = [abs(float(r["delta_pp"])) for r in resolution if r["signal"] == kind]
    assert len(changes) == 12 and max(changes) < limit
print("Verified 17 graphical components, survival delays, spectral overlap, OH widths, time windows, bond projections,")
print("coordination contrasts, 300 K comparisons, distinct survival summaries,")
print("oxygen motion, librational sensitivity, shielding bound, pre-edge and spectral windows.")
