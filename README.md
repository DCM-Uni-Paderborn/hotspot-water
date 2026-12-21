# Hot OH Stretches, Cool Hydrogen Bonds: Vibrational Nonequilibrium in Liquid Water

Analysis data and code for the Letter and its Supporting Information (SI).

The comparison separates two effects in flexible SPC/Fw water. Changing **where**
kinetic energy resides changes the relation between total kinetic energy and
hydrogen-bond coordination. Switching the **preferred OH stretch** reverses the
mode imbalance at nearly fixed total stretching energy. The early absolute
imbalance subsides under sustained driving. The preferred mode still carries
57–59% of the excess stretching kinetic energy above the 300 K reference.

## Reproduce the analysis

From the repository root, with Python and Make:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
make PYTHON=.venv/bin/python
```

Tested with Python 3.14.6. For systems without Make, run
`hotspot_analysis.py`, `water_controls.py`, `letter_figures.py`,
`letter_panels.py` and `verify.py` in that order using the same interpreter.
The analysis reads local files only. No CP2K run or external data download is
needed for the reported postprocessing. Unmodified image dimensions and colors
matter for the digitization. Check the source files with
`shasum -a 256 -c SHA256SUMS`.

The scripts create CSV files and vector PDF components in `results/` (R)
and `control_results/` (C). The maps in Fig. 2 use the original raster fields.
For stacked figures, read the components in the order listed below, top to
bottom. All energy entries use kJ per mole of water, except the O-O projection
which is per mole of pairs, and the separate bond-projection check in meV
per degree of freedom. Fit times are in ps and shieldings are in ppm.

## What is reproducible

The starting point is the supplied numerical summaries, fitted parameters
and plotted traces. The code reproduces the postprocessing, not the underlying
atomistic simulations, electronic-structure calculations, trajectory resampling
or fits to individual bond histories. There are no matching 300 K survival fits,
joint geometry map, pair-velocity traces or pair interaction energies here.
The 22% increase refers to **newly formed bonds relative to 325 K**. It is not
evidence of a larger binding energy or a measured increase over 300 K.

S and A refer to predominantly symmetric and predominantly asymmetric driving,
not pure normal modes. For the ensemble study the centers are 3592 and
3670 cm^-1 on a 300 K background. The nominal peak parameter is 400 K.
The 400 K *initial condition* is a separate single-run control. The driven
ensemble uses 100 starts spaced by 1 ps from a common equilibrium trajectory,
not 100 demonstrably independent samples. The seven libration comparisons
use overlapping intervals. Displayed confidence intervals are source summaries,
not new statistical estimates obtained from plot pixels.

## Source and output map

| Paper item | Inputs and treatment | Generated outputs |
|---|---|---|
| Fig. 1a,b and SI S1 | Two 10–25 ps projections in `inputs/power_spectrum_and_their_projection_temperature/`. The long filename suffixes were shortened. Each ordinate was calibrated separately. | C: `stretch_projection.pdf`, `stretch_projection.csv` |
| Fig. 1c,d, Table S1, graphical abstract | Four energy tables in `inputs/mode_projection_KE/`. Means and confidence limits transcribed in `hotspot_analysis.py`. Kinetic scales use 2K/(fR). The graphic is a schematic. | R: `energy.pdf`, `kinetics.csv`, `kinetic_scales.csv`, `toc.pdf` |
| Fig. 1e,f and SI S2 | Two `mode_projection_kinetic_energy_hotspot_*_method-2.png` plots in the same folder. Curves from the plots, mean markers from Table S1. | C: `mode_transient.pdf`, `mode_transient.csv`, `mode_windows.csv` |
| SI velocity check | Three `inputs/mode_projection_KE/from_pdf_mode_ke_*.png` plots. Calibrate each vertical axis from ticks and read dashed averages. | C: `bond_projection.csv` |
| Fig. 2a, Fig. S1 and SI S3 | `controls/05-21/` (400 K start, 3606/3677 cm^-1) and `controls/06-03/` (300 K start, 176 ps restart). Smoothed counts and separate autocorrelations. Only common visible columns contribute to matched lag bins. | C: `network.pdf`, `preparation.pdf`, `contact_counts.csv`, `pilot_acf_matched.csv`, `hot_start_acf.csv` |
| Fig. 2b, Fig. S2, Table S2 | Four coordination plots in `inputs/mode_projection_KE/`. Six printed class fractions and a pooled remainder. D2A2 interval limits use calibrated end caps. The distance is half the sum of absolute class differences. | R: `coordination.csv`, `coordination.pdf`. C: `network.pdf` |
| Fig. 2c–e and SI S5 | `inputs/HB_2D_density_difference_1x3.png`. Crops of the supplied density differences with their shared scale, not a reconstruction of individual distances. | C: `network.pdf` |
| Fig. 3a,b,d, Tables S3–S5 | `inputs/ensemble_statistics.csv` contains trajectory-wide counts, the corresponding D2A2 estimates, and fit parameters. `inputs/Configuration/` contains the two source survival plots. The earlier counts are kept separate from Table S2. | R: `network.csv`, `persistence.pdf`, `restricted_means.csv`. C: `exchange.pdf` |
| Fig. 3c, Fig. S3 and Table S6 | Three O-O projections in `inputs/mode_projection_KE/`. Averages of visible traces, checked across color tolerances and averaging windows. The stretch-window check uses the multi-window plot in `controls/06-29/`. | C: `exchange.pdf`, `pair_motion.pdf`, `pair_kinetics.csv`, `pair_sensitivity.csv`, `stretch_windows.csv` |
| Fig. S4 and Table S7 | Seven paired correlation and libration plots in `controls/06-29/`. Compare variable and common lag ranges and two integration bands. | C: `libration.pdf`, `libration_pairs.csv` |
| Fig. 4 and SI S11 | Four broadened profiles in `inputs/XAS_XES_NMR_with_different_FWHM/` with an explicit 325 K reference. Gaps wider than three columns are not bridged. | C: `profiles.pdf`, `profiles_325K.csv`, `preedge_325K.csv` |
| Fig. S5 and Tables S8–S10 | `inputs/site_statistics.csv` gives unconvolved site statistics. The population-only bound also uses Table S2. It assumes representative class weights in the smaller shielding samples. The rounding allowance is not a sampling interval. | R: `shielding.pdf`, `isotropic_widths.csv`, `shielding.csv`, `shielding_bounds.csv` |
| Fig. S6, Tables S11–S12 and SI S11–S12 | `controls/08-30/` and `controls/08-31/` provide atomic kinetic traces and separate auxiliary spectra. Normalize each spectrum to unit area before comparing windows. The auxiliary control must not be substituted for the explicit 325 K reference. | C: `spectroscopy.pdf`, `atomic_temperature.csv`, `*_profiles.csv`, `spectral_windows.csv`, `spectral_resolution.csv`, `preedge_auxiliary.csv` |

### Stretch selectivity under continuous driving

Extract the median ordinate in each visible column of the two stretch
curves and the bend. The frame spans 0–25 ps and 1–9 kJ/mol. Skip the
frame edges, legend and ticks. Interpolate short gaps between visible
columns, never extrapolate to the frame. The first common usable time
is approximately 0.15 ps. For each window integrate the three traces by
trapezoids over their observed time span and divide by that span. The
preferred fraction is the ratio of two increments over the **mode-specific**
300 K means: that of the preferred stretch to that of both stretches together.
The early interval starts at 0.15, 0.20 or 0.25 ps and ends at 1 ps.
The late interval starts at 5, 10 or 14 ps and ends at the last visible column.
The nominal RGB tolerance per channel is 15, with checks at 5 and 35.
These are graphical sensitivities, not independent samples. Neither a
thermostat work integral nor a mode-to-mode energy flux is available.

The separate bond-projection check uses the reduced mass and radial velocity
of each OH or O-O pair, or the center-of-mass kinetic energy divided by three.
All O-O neighbors within 3.5 Å enter that check. These projections are not
additive contributions to Table S1. For the HOH bend use only the orthogonal
decomposition, not an approximate moment of inertia about a fixed oxygen.

### Oxygen K-edge pre-edge

Figure 4c enlarges the first peak on the original calculated energy scale.
For the 325 K comparison, use visible maxima within 547.2–548.2 and 549.0–550.1 eV.
The relative height difference is 100 times the A/S ratio minus 100.
Do not integrate through occlusions in those superimposed curves.

Table S12 uses the *separate* auxiliary S and A spectra. Normalize over 545–570 eV.
Broaden the 0.1 eV input in quadrature to total Gaussian full widths of 0.5
and 0.8 eV. Compare the first peak with the integrated fraction below 548.5 eV.
Peak height and spectral weight have different orderings. The window includes
the tail of the neighboring band. Neither quantity measures a site-resolved
charge-transfer asymmetry. The two series are not independent replicates.

### Numerical checks

For each exponential with weight w and time constant tau, integrate the survival
function through T as w tau [1 - exp(-T/tau)]. Subtract the 325 K integral
from the driven integral. Figure 3d uses rounded fit coefficients throughout,
including at infinity. Tables S4 and Fig. 3a,b retain the reported full means.
Tiny last-digit differences are expected. The rounding envelope evaluates all
corners of the printed coefficient intervals. It does not quantify fit error.

`make verify` rechecks the generated results, independently integrates the
survival curves by quadrature and verifies the late contribution, all ten O-O
time bins, the librational correlations, the shielding bound, pre-edge contrasts and the effects
of spectral broadening.

### Simulation settings and limits

The four files in `reference/` document SI S1 and S9. The equilibrium input
specifies the flexible force field, periodic box, thermostat and time step.
The PSF documents molecular connectivity. The other inputs illustrate the NMR
and oxygen K-edge settings. They are **reference examples**, not a standalone
production bundle. Their coordinate files, basis libraries and restart data
are not supplied. No trial hotspot parameters have been substituted for the
production settings. Repeating the simulations or classifying the shielding
sites frame by frame requires the original production inputs, configurations,
trajectory and tensor data from the authors.
