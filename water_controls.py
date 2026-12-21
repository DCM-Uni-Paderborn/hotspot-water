"""Independent analysis of the 2026 pilot controls. Run with Python, Pillow, NumPy and Matplotlib.

Only the original, labelled curves are sampled. No thermostat trajectories
are available. Keep each preparation, sampling window and observable distinct.
"""
import csv
from pathlib import Path
import re
import numpy as np
from PIL import Image

BASE = Path(__file__).resolve().parent
SRC = BASE / "controls"
OUT = BASE / "control_results"
OUT.mkdir(exist_ok=True)
purple, green, red = (148, 0, 211), (0, 158, 115), (255, 0, 0)
keys = ["August reference", "S", "A"]


def export(name, columns, rows):
    with (OUT / f"{name}.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns.split())
        for row in rows:
            writer.writerow(round(float(z), 7) if isinstance(z, (float, np.floating)) else z
                            for z in row)


def find(pattern):
    results = list(SRC.glob(pattern))
    assert len(results) == 1, results
    return results[0]


def panel(pattern):
    f = find(pattern) if isinstance(pattern, str) else pattern
    arr = np.asarray(Image.open(f).convert("RGB"))
    h, w, _ = arr.shape
    # Long neutral lines are the frame. Use only its outer edges, as dense
    # black traces can create additional apparent horizontal rules.
    black = (arr[:, :, 0] < 155) & (arr[:, :, 1] < 155) & (arr[:, :, 2] < 155)
    def limits(a):
        u = np.flatnonzero(a)
        return np.mean(u[u <= u[0]+7]), np.mean(u[u >= u[-1]-7])
    left, right = limits(black.sum(0) > .53*h)
    top, bottom = limits(black.sum(1) > .53*w)
    assert right-left > .54*w and bottom-top > .53*h
    return arr, (left, right, top, bottom)


def trace(img, color, xr, yr, *, legend=(.76, .15), tol=18, edge=0):
    arr, (l, r, top, bottom) = img
    mask = np.ones(arr.shape[:2], dtype=bool)
    for plane, c in enumerate(color):
        channel = arr[:, :, plane]
        mask &= (channel >= max(0, c-tol)) & (channel <= min(255, c+tol))
    y, x = np.where(mask)
    ok = ((x >= l) & (x <= r) & (y >= top-6) & (y <= bottom+6) &
          ~((x > l + (r-l)*legend[0]) & (y < top + (bottom-top)*legend[1])))
    if color == (0, 0, 0):
        ok &= (x > l+8) & (x < r-8) & (y > top+8) & (y < bottom-8)
    x, y = x[ok], y[ok]
    cap = np.inf
    low = np.full(arr.shape[1], cap)
    high = np.full(arr.shape[1], -cap)
    np.minimum.at(low, x, y)
    np.maximum.at(high, x, y)
    col = np.where(np.isfinite(low))[0]
    v = .5 * (low[col]+high[col])
    xx = xr[0]+(xr[1]-xr[0])*(col-l)/(r-l)
    yy = yr[0]+(yr[1]-yr[0])*(bottom+edge-v)/(bottom-top)
    return xx, yy


def moments(x, y):
    density = np.maximum(0, y)
    area = np.trapezoid(density, x)
    mu = np.trapezoid(density*x, x)/area
    sd = np.sqrt(np.trapezoid(density*(x-mu)**2, x)/area)
    return area, mu, sd


def get_spectra():
    spec = {}
    rows = []
    xas_reads = {}
    for kind, xr, upper, color, unit in [
        ("H", [14, 32], [.18]*3, purple, "ppm"),
        ("O", [180, 300], [.035]*3, green, "ppm"),
        ("XAS", [545, 570], [.4, .35, .35], purple, "eV"),
        ("XES", [510, 550], [2.5, 3, 3], purple, "eV")]:
        xx = np.linspace(*xr, 1801)
        cols = [xx]
        for j, state in enumerate(["equilibrium", "hotspot_symmetry", "hotspot_asymmetry"]):
            if kind in ["H", "O"]:
                pat = f"08-30/{state}_NMR_{kind}_*.png"
                xlim = xr
            else:
                pat = ("08-31/" if not j else "08-30/") + f"{kind}_{state}_*raw*.png"
                xlim = [500, 550] if not j and kind == "XES" else xr
            frame = panel(pat)
            vals = []
            for tolerance, edge in [(18, 0), (0, 0), (50, 0), (18, -.5), (18, .5)]:
                x, y = trace(frame, color, xlim, [0, upper[j]], tol=tolerance, edge=edge,
                             legend=(.825, .115))
                yy = np.maximum(0, np.interp(xx, x, y, left=0, right=0))
                vals.append(moments(xx, yy))
                if kind == "XAS" and j:
                    xas_reads.setdefault(j, []).append(yy / vals[-1][0])
                if len(vals) == 1:
                    area, mu, sd = vals[0]
                    spec[kind, j] = xx, yy / area
                    cols.append(yy / area)
            mu_range = np.array(vals)[:, 1]
            rows.append([kind, keys[j], unit, area, mu, sd, mu_range.min(), mu_range.max()])
            print(kind, keys[j], "integral, center, width, sensitivity",
                  np.round([area, mu, sd, mu_range.min(), mu_range.max()], 5))
        export(kind+"_profiles", "coordinate reference S A", zip(*cols))
    export("spectra", "observable state unit area centroid width centroid_min centroid_max", rows)
    window_sensitivity(spec["XAS", 1][0], xas_reads)
    return spec


def band_fraction(x, y, lo, hi):
    """Include both endpoints even when neither falls on a sampling point."""
    assert x[0] <= lo < hi <= x[-1]
    grid = np.r_[lo, x[(x > lo) & (x < hi)], hi]
    return np.trapezoid(np.interp(grid, x, y), grid)


def window_sensitivity(x, readings):
    """Vary the two plot readings independently. This is not a sampling interval."""
    data, bands = [], []
    cuts = [(545., 547.2), (547.2, 548.2), (548.2, 548.5), (545., 548.5)]
    edges = np.linspace(548.2, 548.8, 61)
    windows = cuts + [(545., edge) for edge in edges]
    for width in (.1, .5, .8):
        sigma = np.sqrt(width**2 - .1**2) / np.sqrt(8 * np.log(2))
        combined = []
        for state in [1, 2]:
            series = []
            for y in readings[state]:
                if sigma:
                    dx = x[1] - x[0]
                    n = int(np.ceil(6 * sigma / dx))
                    weights = np.exp(-.5 * (np.arange(-n, n+1)*dx/sigma)**2)
                    y = np.convolve(y, weights / weights.sum(), mode="same")
                y = y / np.trapezoid(y, x)
                series.append([band_fraction(x, y, lo, hi) for lo, hi in windows])
            combined.append(np.asarray(series))
        s, a = combined
        contrast = 100 * (a[:, None, :] - s[None, :, :])
        for values in (s, a):
            np.testing.assert_allclose(values[:, :3].sum(1), values[:, 3], atol=1e-12, rtol=0)
        for j, (lo, hi) in enumerate(windows):
            values = [s[0, j], a[0, j], contrast[0, 0, j],
                      contrast[:, :, j].min(), contrast[:, :, j].max()]
            if j < len(cuts):
                bands.append([width, lo, hi, *values])
            else:
                data.append([width, hi, *values])
    export("preedge_bands", "fwhm_eV lower_eV upper_eV S_fraction A_fraction A_minus_S_pp "
           "readout_min_pp readout_max_pp", bands)
    export("preedge_cutoffs", "fwhm_eV upper_eV S_fraction A_fraction A_minus_S_pp "
           "readout_min_pp readout_max_pp", data)


def counts():
    rows, curves = [], {}
    for batch, color, eqs in [("05-21", green, ["300", "400"]), ("06-03", red, ["300"])]:
        for state in eqs+["S", "A"]:
            if batch == "05-21":
                names = {"S": "hotspot symmetry", "A": "hotspot asymmetry"}
                pattern = names.get(state, f"equilibrium {state}")+"*moving*"
                yr = {"300": [200, 250], "400": [170, 230]}.get(state, [180, 250])
                length = 15 if state == "300" else 25
            else:
                pattern = "number_of_hb_"+{"300": "300K", "A": "hotspot_asy",
                                          "S": "hotspot_sy"}[state]+"*"
                yr, length = [200, 245], 25
            frame = panel(batch+"/"+pattern)
            x, y = trace(frame, color, [0, length], yr)
            assert len(x) > .94*(frame[1][1]-frame[1][0])
            curves[batch, state] = x, y
            for t in (0, 5, 10, 15, 20):
                if t >= length:
                    continue
                seg = y[(x >= t) & (x < t+5)]
                rows.append([batch, state, t, t+5, seg.mean(), seg.mean()*2/125])
            print(batch, state, "last 15 ps", round(y[x >= length-15].mean(), 3),
                  "blocks", [round(float(r[4]), 2) for r in rows if r[:2] == [batch, state]])
    export("contact_counts", "batch state relative_from_ps relative_to_ps mean_pairs per_water", rows)
    return curves


def atomic_temperature():
    rows = []
    for state, pat in zip(keys, ["statistical", "hotspot_symmetry", "hotspot_asymmetry"]):
        frame = panel("08-30/seperated_temperature_"+pat+"*")
        for t, u in [(0, 5), (5, 10), (10, 15), (15, 20), (20, 25), (5, 25), (14, 25)]:
            v = []
            for color in [purple, green]:
                x, y = trace(frame, color, [0, 25], [250, 550], legend=(.82, .13))
                v.append(y[(x >= t) & (x < u)].mean())
            rows.append([state, t, u, *v, (2*v[0]+v[1])/3])
        print(state, "H O total 5-25", np.round(rows[-2][3:], 2))
    export("atomic_temperature", "state start_ps end_ps H_K O_K T_K", rows)





def acf_pilot():
    f = panel("06-03/hydrogen_bond_relaxation*")
    colors = [(229, 30, 16), (0, 114, 178), (240, 228, 66)]
    rows = []
    centers = (1, 3, 5, 6, 10)
    curves = []
    for state, col in zip(["300 K", "S", "A"], colors):
        x, y = trace(f, col, [0, 12], [0, 1], tol=28, legend=(0, .33))
        assert np.max(np.abs(np.diff(y[(x > .25) & (x < 6.5)]))) < .03
        # Where two lines overlap, average the visible data only. Keep the
        # fraction of observed columns for every bin. No extrapolation.
        for center in centers:
            use = np.abs(x-center) < .25
            rows.append([state, center, np.mean(y[use]), use.sum()])
        curves.append((x, y))
        print("June C(t)", state, np.round([z[2] for z in rows[-5:]], 4))
    export("pilot_acf", "state bin_center_ps average_C visible_columns", rows)
    # Pairwise comparison on the same columns across traces, to avoid a
    # shifted center when curves are partly superposed.
    common = set(curves[0][0]).intersection(*[set(xx) for xx, yy in curves[1:]])
    t = np.array(sorted(common))
    vals = np.array([np.interp(t, xx, yy) for xx, yy in curves])
    matched = []
    for c in centers:
        ok = abs(t-c) < .25
        assert ok.sum() >= 28
        matched.append([c, ok.sum(), *np.mean(vals[:, ok], axis=1)])
    export("pilot_acf_matched", "lag_ps n_common_columns reference S A", matched)
    may = panel("05-21/relax*")
    may_curves = [trace(may, col, [0, 12], [0, 1], tol=16, legend=(0, .33))
                  for col in [(0, 0, 0), *colors[1:], colors[0]]]
    samples = []
    for c in (1, 3, 5):
        common = set.intersection(*(set(x[abs(x-c)<.25]) for x, _ in may_curves))
        assert len(common) > 40
        samples.append([c, len(common), *[np.mean(np.interp(sorted(common), x, y))
                                         for x, y in may_curves]])
    export("hot_start_acf", "lag_ps n_common_columns reference_300 S A reference_400", samples)
    return curves, may_curves


def window_pairs():
    # 29 June: seven deliberately chosen, overlapping windows. Repeated start
    # times are not independent samples. Use the actual lag ranges on the axes.
    rows = []
    for f in sorted(SRC.glob("06-29/HB*png")):
        tail = f.name.split("timeintervall_")[-1]
        a, b, c, d = [float(z) for z in re.findall(r"\d+(?:\.\d+)?", tail)]
        lag = float(f.name.split("plus_")[1].split("_")[0])
        hb = panel(f)
        lib = panel("06-29/vDOS*"+tail)
        yhb = {5: [.100, .16], 6: [.10, .135], 6.5: [.102, .124]}[lag]
        ylib = [.13 if a == 16.5 else .14, .23]
        measurements = []
        for color in [purple, green]:
            x, y = trace(lib, color, [350, 700], ylib, legend=(.80, .16), tol=25)
            freq = np.arange(355., 696.)
            profile = np.interp(freq, x, y)
            area = np.trapezoid(profile, freq)
            x, y = trace(hb, color, [lag, 7.5], yhb, legend=(.74, .22), tol=25)
            k = (x > lag+.04) & (x < 7.46)
            slope = -np.polyfit(x[k], np.log(y[k]), 1)[0]
            slope_linear = -np.polyfit(x[k], y[k], 1)[0]
            k2 = (x > 6.55) & (x < 7.45)
            rate_common = -np.polyfit(x[k2], np.log(y[k2]), 1)[0]
            ix = (freq >= 400) & (freq <= 650)
            area_core = np.trapezoid(profile[ix], freq[ix])
            measurements.append([area, slope, slope_linear, rate_common, area_core])
        one, two = np.array(measurements)
        rel = 100*(two/one-1)
        rows.append([a, b, c, d, lag, *one, *two, *rel])
        print("paired", a, c, "area%, log slope%, absolute slope%, common lag, core", np.round(rel, 3))
    export("libration_pairs",
           "t1 u1 t2 u2 lag_min area1 lograte1 rate1 common1 core1 area2 lograte2 rate2 common2 "
           "core2 delta_area_pct delta_lograte_pct delta_rate_pct delta_common_pct delta_core_pct", rows)
    return np.array(rows)


def intensity(spec):
    rows = []
    for kind in ["H", "O", "XAS", "XES"]:
        x, ref = spec[kind, 0]
        for j in range(3):
            x, y = spec[kind, j]
            quant = np.interp([.10, .25, .50, .75, .90], np.cumsum(y)/y.sum(), x)
            diff = .5*np.trapezoid(abs(y-ref), x)
            intervals = {"XAS": [(545, 548.5), (548.5, 554), (559, 564)],
                         "XES": [(528, 531.7), (531.7, 533.9), (533.9, 535.5)]}
            for start, end in intervals.get(kind, [(x[0], x[-1])]):
                sel = (x >= start) & (x <= end)
                area = band_fraction(x, y, start, end)
                peak = np.max(y[sel])
                loc = x[sel][np.argmax(y[sel])]
                rows.append([kind, keys[j], start, end, area, peak, loc,
                             100*(peak/ref[sel].max()-1), *quant, quant[-1]-quant[0], diff])
    export("spectral_windows", "signal state from to fraction height location height_delta_pct "
           "q10 q25 q50 q75 q90 width80 TV", rows)



def stretch_transient():
    a, (left, right, top, bottom) = panel("06-29/compare_different_time_window*")
    bands = [(3530, 3590), (3600, 3630), (3680, 3700)]
    windows = [(0, 2.5, purple), (8, 10.5, (0, 255, 0)), (14, 25, (0, 0, 255))]
    results = []
    for tol in (10, 18, 35):
        peaks = []
        for start, end, color in windows:
            mask = np.all(np.abs(a.astype(np.int16) - np.array(color, np.int16)) <= tol, axis=2)
            row, col = np.where(mask)
            freq = 3450 + 350 * (col - left) / (right - left)
            height = 1.2 * (bottom - row) / (bottom - top)
            # The legend starts above 3750. Purple is reused at 4-6.5 ps;
            # the early trace is the upper envelope in all three peak regions.
            peaks.append([max(height[(freq >= lo) & (freq <= hi)]) for lo, hi in bands])
        peaks = np.asarray(peaks)
        assert np.all(peaks[0] > peaks[1:].max(0))
        for j, (start, end, _) in enumerate(windows):
            for k, (lo, hi) in enumerate(bands):
                results.append([tol, start, end, lo, hi, peaks[j, k],
                                100 * (peaks[j, k] / peaks[-1, k] - 1)])
    export("stretch_windows", "tolerance start_ps end_ps low_cm1 high_cm1 peak excess_vs_late_pct",
           results)


def spectral_resolution(spectra):
    results, low_energy = [], []
    for kind, lo, hi in [("XAS", 548.5, 554), ("XES", 533.9, 535.5)]:
        x = spectra[kind, 0][0]
        dx = x[1] - x[0]
        sel = (x >= lo) & (x <= hi)
        for fwhm in (0.1, 0.5, 0.8, 1.0):
            # The digitized profiles already contain a Gaussian of FWHM 0.1 eV.
            sigma = np.sqrt(fwhm**2 - 0.1**2) / np.sqrt(8 * np.log(2))
            filt = np.ones(1)
            if sigma > 0:
                n = int(np.ceil(6 * sigma / dx))
                filt = np.exp(-0.5 * (np.arange(-n, n + 1) * dx / sigma)**2)
                filt /= filt.sum()
            for j, label in enumerate(["control", "S", "A"]):
                y = np.convolve(spectra[kind, j][1], filt, mode="same")
                y /= np.trapezoid(y, x)
                area = band_fraction(x, y, lo, hi)
                peak = np.max(y[sel])
                if kind == "XAS" and fwhm <= .8 and j:
                    # At larger widths the first peak merges into the shoulder.
                    window = (x >= 547.2) & (x <= 548.2)
                    index = np.flatnonzero(window)[np.argmax(y[window])]
                    assert y[index-1] < y[index] and y[index+1] < y[index]
                    low_energy.append([fwhm, label, x[index], y[index], y[index]/peak,
                                       band_fraction(x, y, 545, 548.5)])
                if j == 0:
                    ref_area, ref_peak = area, peak
                results.append([kind, fwhm, label, area, peak, 100 * (area - ref_area),
                                100 * (peak / ref_peak - 1)])
    export("preedge_auxiliary", "fwhm_eV state maximum_eV peak_per_eV ratio low_fraction",
           low_energy)
    export("spectral_resolution", "signal fwhm_eV state fraction height delta_pp delta_height_pct",
           results)


if __name__ == "__main__":
    spectra = get_spectra()
    counts()
    atomic_temperature()
    acf_pilot()
    window_pairs()
    intensity(spectra)
    stretch_transient()
    spectral_resolution(spectra)
