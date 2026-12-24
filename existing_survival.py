"""Four-condition survival of bonds present at the time origin (SI S6)."""
import csv

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from PIL import Image

from letter_figures import colors, marks, save, styles, title
from water_controls import BASE, export

LEVELS = np.array([30, 20, 10, 5, 2.5])
PIXEL = .45 / 862
STATES = ("300 K", "325 K", "S", "A")


def digitize():
    with Image.open(BASE / "inputs/existing_survival_5-25ps.png") as im:
        assert im.size == (1920, 1026)
        r, g, b = np.asarray(im.convert("RGB"), dtype=np.int16)[60:901, 224:1624].transpose(2, 0, 1)
    # Axis limits from the enlarged plot. Omit the frame and tick marks.
    t = .5 + 2.5 * (np.arange(r.shape[1]) + 224 - 202) / 1441
    v = PIXEL * (903 - 60 - np.arange(r.shape[0]))
    channels = [b - np.maximum(r, g), g - np.maximum(b, r),
                255 - np.maximum.reduce((r, g, b)), r - np.maximum(g, b)]
    curves = {}
    for state, contrast in zip(STATES, channels, strict=True):
        lines = []
        for threshold in (120, 60, 180):
            use = contrast >= threshold
            use[:238, 680:] = False  # legend
            if state == "S":
                use[-18:] = False  # black lower ticks
            visible = use.any(axis=0)
            assert t[visible][0] < .57 and t[visible][-1] > 2.9
            assert np.diff(t[visible]).max() < .025 and use.sum(axis=0).max() < 8
            y = (use[:, visible] * v[:, None]).sum(0) / use[:, visible].sum(0)
            line = np.interp(t, t[visible], y)
            assert np.diff(line).max() < .001
            lines.extend(line + offset * PIXEL for offset in (0, -.5, .5))
        curves[state] = np.array(lines)
    return t, curves


def crossings(t, lines):
    times = []
    for line in lines:
        # First downward crossing, ignoring small upward pixel steps.
        y = np.minimum.accumulate(line)
        assert y[-1] < LEVELS[-1]/100 and y[0] > LEVELS[0]/100
        times.append(np.interp(LEVELS/100, y[::-1], t[::-1]))
    return np.array(times)


def analyze(t, curves, scale):
    ref = crossings(t, curves["300 K"])
    rows, delays, tails = [], {}, []
    x = np.linspace(1., 2.5, 1501)
    for state in STATES:
        line = np.interp(x, t, curves[state][0])
        area = np.trapezoid(line, x) * 1000
        tails.append([state, line[0], line[-1], area, area / line[0]])
        if state not in scale:
            continue
        times = crossings(t, curves[state])
        # Each plotted line can be read independently. The 81 combinations
        # are a sensitivity analysis, not a sample of molecular histories.
        delay = 100 * (times[:, None, :] / ref[None, :, :] - 1)
        excess = 1000 * (times[:, None, :] - scale[state] * ref[None, :, :])
        nominal = delay[0, 0]
        lo, hi = delay.min((0, 1)), delay.max((0, 1))
        delays[state] = (nominal, lo, hi)
        for j, p in enumerate(LEVELS):
            rows.append([state, p, ref[0, j], times[0, j], 1000*(times[0, j] - ref[0, j]),
                         nominal[j], lo[j], hi[j], 100*(scale[state]-1), excess[0, 0, j],
                         excess[:, :, j].min(), excess[:, :, j].max()])
    export("existing_delays", "state survival_pct ref_ps driven_ps delay_fs delay_pct "
           "low_pct high_pct scale_pct residual_fs low_fs high_fs", rows)
    export("existing_tail", "state survival_1ps survival_2p5ps area_fs conditional_fs", tails)
    return delays


def plot(t, curves, scale, delays):
    fig = plt.figure(figsize=(6.55, 4.65))
    grid = fig.add_gridspec(2, 2, left=.10, right=.97, top=.92, bottom=.105,
                            hspace=.65, wspace=.34, height_ratios=[1, 1])
    a, b, c = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]), fig.add_subplot(grid[1, :])
    title(a, "(a)  Bonds present at time zero")
    title(b, "(b)  Excess survival over 300 K")
    title(c, "(c)  Time to reach a given survival fraction")
    for ax in (a, b):
        ax.set(xlabel="Time (ps)", xlim=(.6, 2.9), xticks=[.6, 1, 1.5, 2, 2.5, 2.9])
    a.set(ylabel="Survival (%)", ylim=(0, 37), yticks=[0, 10, 20, 30])
    b.set(ylabel="Percentage points", ylim=(0, .93), yticks=[0, .2, .4, .6, .8])
    for i, state in enumerate(STATES):
        a.plot(t, 100*curves[state][0], color=colors[i], ls=styles[i], lw=1.25, label=state)
    legend = dict(frameon=True, framealpha=1, edgecolor="none", facecolor="white")
    a.legend(loc="upper right", ncol=2, fontsize=7.6, columnspacing=.9, handlelength=1.7, **legend)
    # Only the display of differences uses time bins.
    bins = np.arange(600, 2900, 50)[:, None] / 1000 + (np.arange(50) + .5) / 1000
    ref = curves["300 K"][0]
    baseline = np.interp(bins, t, ref)
    b.text(.80, .69, "A", color=colors[3], weight="bold")
    b.text(.80, .12, "S", color=colors[2], weight="bold")
    for i, state in enumerate(STATES[2:], 2):
        observed = np.interp(bins, t, curves[state][0])
        predicted = np.interp(bins / scale[state], t, ref)
        for y, ls in [(observed, "-"), (predicted, ":")]:
            b.plot(bins.mean(1), 100*(y-baseline).mean(1), color=colors[i], ls=ls, lw=1.5)
        center, low, high = delays[state]
        c.axhline(100*(scale[state]-1), color=colors[i], lw=1.3, ls=":")
        c.errorbar(LEVELS, center, yerr=[center-low, high-center], color=colors[i],
                   fmt=marks[i]+"-", lw=1.2, ms=4.5, capsize=3, label=state)
    c.set_xscale("log")
    c.minorticks_off()
    c.set(xlim=(35, 2.15), ylim=(0, 5.2), xticks=LEVELS, xticklabels=[f"{p:g}" for p in LEVELS],
          xlabel="Bonds still intact (%)", ylabel="Delay vs 300 K (%)")
    handles, _ = c.get_legend_handles_labels()
    handles.append(Line2D([], [], color="#435264", ls=":", lw=1.4, label="Uniform time stretch"))
    c.legend(handles=handles, loc="upper left", ncol=3, columnspacing=1.5, **legend)
    save(fig, "existing_survival")


if __name__ == "__main__":
    with (BASE / "inputs/continuous_means.csv").open() as stream:
        means = {r["state"]: float(r["existing_ps"]) for r in csv.DictReader(stream)}
    scale = {s: means[s]/means["300 K"] for s in STATES[2:]}
    t, curves = digitize()
    plot(t, curves, scale, analyze(t, curves, scale))
