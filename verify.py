"""Regression checks for the paper and supporting figures, run from this directory."""
import csv
from pathlib import Path

import numpy as np

results = Path("results")
controls = Path("control_results")


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


for folder, figures in [(results, "energy coordination persistence shielding toc"),
                        (controls, "stretch_projection network exchange profiles preparation "
                                   "pair_motion libration spectroscopy")]:
    for figure in figures.split():
        pdf = folder / (figure + ".pdf")
        assert pdf.read_bytes().startswith(b"%PDF-") and pdf.stat().st_size > 3000, pdf

scales = rows(results / "kinetic_scales.csv")
np.testing.assert_allclose([float(r["total_K"]) for r in scales], [300.25, 325.09, 340.89, 340.01],
                           atol=.01)
coordination = rows(results / "coordination.csv")
np.testing.assert_allclose([float(r["D2A2"]) for r in coordination], [.5398, .4667, .542, .5424])
assert max(float(r["TV_vs_300"]) for r in coordination[2:]) < .003

# Independently integrate the printed fit parameters with numerical quadrature.
fits = rows(results / "network.csv")
assert [r["state"] for r in fits] == ["325 K", "S", "A"]


def integrate(row, t):
    w = float(row["formed_slow_fraction"])
    slow, fast = float(row["formed_slow_ps"]), float(row["formed_fast_ps"])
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

pairs = rows(controls / "pair_kinetics.csv")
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
first = rows(controls / "preedge_325K.csv")
assert [r["state"] for r in first] == ["325 K", "S", "A"]
np.testing.assert_allclose([float(r["ratio"]) for r in first], [.404, .370, .383], atol=.0005)
eq, s, a = [float(r["first_au"]) for r in first]
assert s < a < eq and .03 < a/s - 1 < .035
aux = rows(controls / "preedge_auxiliary.csv")
for width, contrast in [(.1, 3.7), (.5, 1.3), (.8, .2)]:
    s, a = [r for r in aux if float(r["fwhm_eV"]) == width]
    assert (s["state"], a["state"]) == ("S", "A")
    assert float(a["low_fraction"]) < float(s["low_fraction"])
    np.testing.assert_allclose(100 * (float(a["peak_per_eV"])/float(s["peak_per_eV"]) - 1),
                               contrast, atol=.05)
resolution = rows(controls / "spectral_resolution.csv")
for kind, limit in [("XAS", 1.), ("XES", .15)]:
    changes = [abs(float(r["delta_pp"])) for r in resolution if r["signal"] == kind]
    assert len(changes) == 12 and max(changes) < limit
print("Verified 13 graphical components, energy and coordination contrasts, survival integrals,")
print("oxygen motion, librational sensitivity, shielding bound, pre-edge and spectral windows.")
