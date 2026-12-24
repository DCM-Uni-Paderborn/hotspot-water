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
`letter_panels.py`, `existing_survival.py` and `verify.py` in that order using
the same interpreter.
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
or fits to individual bond histories. At 300 K the mean remaining time
of existing hydrogen bonds is available. The increases under S and A
are 7.7 and 17.7 fs (1.25% and 2.86%). These are differences between
means, not binding energies. The four-condition plot resolves the survival
of existing bonds between 0.5 and 3 ps. The 300 K formation lifetime,
per-trajectory survival curves, pair-velocity traces and pair interaction
energies are unavailable.
Only extrema, not joint density grids, are available for the 300 K comparisons.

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
| Fig. 1a–c and SI S1, S8 | Equilibrium (125–175 ps) and driven (10–25 ps) projections in `inputs/power_spectrum_and_their_projection_temperature/`. The long filename suffixes were shortened. Each ordinate was calibrated separately. | C: `stretch_projection.pdf`, `stretch_projection.csv`, `stretch_overlap.csv` |
| Fig. 1d,e, Table S1, graphical abstract | Four energy tables in `inputs/mode_projection_KE/`. Means and confidence limits transcribed in `hotspot_analysis.py`. Kinetic scales use 2K/(fR). The graphic is a schematic. | R: `energy.pdf`, `kinetics.csv`, `heating.csv`, `kinetic_scales.csv`, `toc.pdf` |
| Fig. 1f,g and SI S2 | Two `mode_projection_kinetic_energy_hotspot_*_method-2.png` plots in the same folder. Curves from the plots, mean markers from Table S1. | C: `mode_transient.pdf`, `mode_transient.csv`, `mode_windows.csv` |
| SI velocity check | Three `inputs/mode_projection_KE/from_pdf_mode_ke_*.png` plots. Calibrate each vertical axis from ticks and read dashed averages. | C: `bond_projection.csv` |
| Fig. 2a and SI S5 | `inputs/Configuration/intramolecular_H_O_distance_density.png` and the harmonic term in `reference/new_water_spc_fw_equilibrate.inp`. The curve marked equilibrium has no explicit temperature. | C: `network.pdf`, `oh_length.csv`, `oh_width.csv`, `oh_harmonic.csv` |
| Fig. S1 and SI S3 | `controls/05-21/` (400 K start, 3606/3677 cm^-1) and `controls/06-03/` (300 K start, 176 ps restart). Smoothed counts and separate autocorrelations. Only common visible columns contribute to matched lag bins. | C: `preparation.pdf`, `contact_counts.csv`, `pilot_acf_matched.csv`, `hot_start_acf.csv` |
| Fig. 2b, Fig. S2, Table S2 | Four coordination plots in `inputs/mode_projection_KE/`. Six printed class fractions and a pooled remainder. D2A2 interval limits use calibrated end caps. The distance is half the sum of absolute class differences. | R: `coordination.csv`, `coordination.pdf`. C: `network.pdf` |
| Fig. 2c–e and SI S5 | `inputs/HB_2D_density_difference_1x3.png`. Crops of the supplied density differences with their shared scale, not a reconstruction of individual distances. | C: `network.pdf` |
| Fig. 3a,b, Table S4, SI S5–S6 | `inputs/continuous_means.csv` contains the four remaining-time means and marginal 95% limits, plus the three available formation means. `inputs/geometry_extrema.csv` contains extrema of joint density differences. Both are numerical transcriptions of the four-condition comparison. | C: `exchange.pdf`, `background_check.csv` |
| Fig. S3, Tables S3 and S5 | `inputs/ensemble_statistics.csv` contains trajectory-wide counts, the corresponding D2A2 estimates, and fit parameters. `inputs/Configuration/` contains the two source survival plots. The earlier counts are kept separate from Table S2. | R: `network.csv`, `persistence.pdf`, `survival_shape.pdf`, `restricted_means.csv`, `survival_tail.csv`. C: `survival_trace.csv` |
| Fig. S4 and SI S6 | Four-condition enlarged survival plot for existing bonds (`inputs/existing_survival_5-25ps.png`), with time stretches from `inputs/continuous_means.csv`. | C: `existing_survival.pdf`, `existing_delays.csv`, `existing_tail.csv` |
| Fig. 3c, Fig. S5 and Table S6 | Three O-O projections in `inputs/mode_projection_KE/`. Averages of visible traces, checked across color tolerances and averaging windows. The stretch-window check uses the multi-window plot in `controls/06-29/`. | C: `exchange.pdf`, `pair_motion.pdf`, `pair_kinetics.csv`, `pair_reference.csv`, `pair_sensitivity.csv`, `stretch_windows.csv` |
| Fig. S6 and Table S7 | Seven paired correlation and libration plots in `controls/06-29/`. Compare variable and common lag ranges and two integration bands. | C: `libration.pdf`, `libration_pairs.csv` |
| Fig. 4a,b and Tables S8–S10 | `inputs/site_statistics.csv` gives unconvolved site statistics, the three proton tensor means and retained site counts. The population-only bound uses Table S2 and assumes representative class weights in the smaller shielding samples. The rounding allowance is not a sampling interval. | R: `shielding.pdf`, `isotropic_widths.csv`, `shielding.csv`, `shielding_bounds.csv` |
| Fig. 4c, Fig. S7 and SI S11 | Four broadened profiles in `inputs/XAS_XES_NMR_with_different_FWHM/` with an explicit 325 K reference. Gaps wider than three columns are not bridged. | C: `preedge.pdf`, `profiles.pdf`, `profiles_325K.csv`, `preedge_325K.csv` |
| Fig. 4d, Fig. S8, Tables S11–S12 and SI S11–S12 | `controls/08-30/` and `controls/08-31/` provide atomic kinetic traces and separate auxiliary spectra. Normalize each spectrum to unit area before comparing windows. The auxiliary control must not be substituted for the explicit 325 K reference. | C: `preedge.pdf`, `spectroscopy.pdf`, `atomic_temperature.csv`, `*_profiles.csv`, `spectral_windows.csv`, `spectral_resolution.csv`, `preedge_auxiliary.csv`, `preedge_cutoffs.csv`, `preedge_bands.csv` |

### Stretch selectivity under continuous driving

The common area is the integral of the minimum of the two projections
after normalizing each to unit area on the same 1 cm^-1 grid. This
measures overlap of spectral shapes, not transfer efficiency. The two
intervals are 3400–3850 and 3450–3800 cm^-1. The input velocity spectra
are not infrared intensities. The 300 K entry has no hotspot center.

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

The heating ratio divides each total kinetic-energy increment over 300 K
by the corresponding 325 K increment. It is not a ratio of total energies.
For the O-O radial comparison, the dashed line in Fig. 3c is the classical
canonical expectation RT/2 for instantaneous geometry selection. The two
reference temperatures in `pair_reference.csv` are analytic benchmarks.
There is no measured 300 K oxygen-pair trace in these inputs.

The separate bond-projection check uses the reduced mass and radial velocity
of each OH or O-O pair, or the center-of-mass kinetic energy divided by three.
All O-O neighbors within 3.5 Å enter that check. These projections are not
additive contributions to Table S1. For the HOH bend use only the orthogonal
decomposition, not an approximate moment of inertia about a fixed oxygen.

### Covalent fluctuations and continuous survival

The pooled OH distribution yields a per-water harmonic energy
k times the sum of the variance and the squared displacement of the mean
from the reference length. The factor of two for two OH groups cancels
the half in the CP2K HARMONIC convention. Read k and the reference length
from the input and convert kcal/mol to kJ/mol using 4.184. Compare only
A against the equilibrium trace. The S trace is obscured except in
parts of the peak and flanks. There is no assignment of its missing
segments or of a numerical temperature to this equilibrium profile.
The nominal readout uses tolerance 1 and zero baseline offset. Varying
both readings independently over tolerances 0, 1, 2 and offsets of
−0.5, 0, +0.5 pixel gives 81 combinations. This is the covalent bond
term, not a hydrogen-bond energy.

**Existing bonds, four conditions (Fig. S4).** The supplied 5–25 ps comparison
is a plot of remaining times, not episodes followed from formation.
`existing_survival.py` uses the zoom at its original 1920 × 1026 resolution.
Calibrate columns 202–1643 to 0.5–3 ps and rows 903–41 to survival 0–0.45.
Exclude the axes and legend. Identify S by darkness and A, 300 K and 325 K
by the excess of red, blue and green over the other two channels.
Average selected rows in each column. Interpolate gaps under 25 fs.
Only Fig. S4b averages differences in 50 fs bins.

For each survival fraction p, interpolate the first downward crossing
on the unsmoothed line centers. Compare the time t for S or A to the
300 K crossing t0. The delay is 100(t/t0 − 1) percent. A uniform stretch
with factor r (ratio of unrounded mean remaining times in Table S4)
predicts 100(r − 1) percent for every p. The residual is t − r t0.
For each trace use contrast thresholds 120 (nominal), 60 and 180
and vertical offsets 0 (nominal) and ±0.5 pixel. The range over all
9 × 9 pairings measures readout sensitivity only. At 5% survival the
residual is about 5 fs for S (range includes zero) and 14 fs for A
(range above zero). These are not tests of statistical significance.
For the conditional remaining time, integrate the nominal survival curve
from 1 to 2.5 ps on a 1 fs grid by trapezoids and divide by survival at 1 ps.
No extrapolation or three-condition fit enters this calculation.

**Three-condition comparison (Fig. S3).** Integrate the visible A and 325 K
survival curves from 0.125 to 2.5 ps
by trapezoids in each curve's native coordinates. Check three color
tolerances (0, 2, 5), splitting at 0.5 ps. S is hidden behind A for
new bonds. The test compares the fits and their source curves over the
same interval, without estimating uncertainties from pixels.

Do not pool the continuous means and the three-condition fit integrals.
The formation means in the four-condition series differ from 325 K by
6.5% and 18.8%. Even the partial integrals of the plotted curves over
0.125–2.5 ps exceed the corresponding tabulated full means for A and
325 K. A change to extrapolation alone cannot explain this. The 22%
increase and the formation-tail analysis apply **only to the three-condition fits**.
The estimator, time origins and frame selections need reconciliation.
The supplied marginal intervals are not intervals for paired differences.
The geometry ratio divides the largest absolute density contrast against
300 K by the corresponding contrast against 325 K for the same drive.
The extrema are a separate reduction from the maps used in Fig. 2.

For a uniform time stretch, multiply both time constants of the 325 K fit
by the ratio of integrated formation lifetimes (drive divided by 325 K).
Compare the prediction at 0.1 ps with the original driven fits.
Figure S3c,d compares the difference from 325 K as a function of time and
the area of this difference above each cutoff, for the fits and the
uniformly rescaled curves. The latter have the same integrated lifetime
as the corresponding driven fits by construction.
For newly formed bonds, set P = C(0.5 ps) and m = area after 0.5 ps divided
by P. The excess area in the tail splits exactly into the change in P times
the mean of the two m values, plus the change in m times the mean of the
two P values. These are parts of one integral, not separate mechanisms.
As a check on the time origin, uniform observation of occupied time in a
stationary ensemble of complete episodes would give a mean residual life
of E[T²]/(2 E[T]) for episode duration T. Apply this check to the formation
fits, not to the separate fits for bonds already present at t = 0. The
latter do not reproduce the prediction and are not pooled with the former.

### Oxygen K-edge pre-edge

Figure 4c enlarges the first peak on the original calculated energy scale.
For the 325 K comparison, use visible maxima within 547.2–548.2 and 549.0–550.1 eV.
The relative height difference is 100 times the A/S ratio minus 100.
Do not integrate through occlusions in those superimposed curves.

For Tables S11–S12 use linear interpolation at both endpoints before
trapezoidal integration, including the 533.9–535.5 eV emission band.
Table S12 uses the *separate* auxiliary S and A spectra. Normalize over 545–570 eV.
Broaden the 0.1 eV input in quadrature to total Gaussian full widths of 0.5
and 0.8 eV. Panel 4d splits 545–548.5 eV into the peak search window
(547.2–548.2 eV) and its two flanks. Interpolate the endpoints before
trapezoidal integration. The peak window gains area under A at 0.1 eV and
loses it at 0.8 eV. The wider window includes part of the neighboring band
and loses area at all three widths. Neither quantity measures site-resolved
charge-transfer asymmetry. The two series are not independent replicates.
Section S12 also varies the upper limit in 0.01 eV steps from 548.2 to
548.8 eV at fixed lower limit 545 eV.
For each Gaussian width and endpoint, compare all pairs of five readings
per trace (RGB tolerance 0, 18 or 50, plus vertical offsets of ±0.5 pixel
at tolerance 18). The envelope measures digitization sensitivity only.

### Numerical checks

For each exponential with weight w and time constant tau, integrate the survival
function through T as w tau [1 - exp(-T/tau)]. Subtract the 325 K integral
from the driven integral. Figure S3c,d uses rounded fit coefficients throughout,
including at infinity. Table S5 and Fig. S3a,b retain the reported fit means.
Tiny last-digit differences are expected. The rounding envelope evaluates all
corners of the printed coefficient intervals. It does not quantify fit error.

`make verify` rechecks the generated results, independently integrates the
survival curves by quadrature and verifies the tail decomposition, the
residual-life check, the four-condition delays and restricted remaining
times, all ten O-O time bins, the librational correlations,
the shielding bound, the sum of the three spectral areas and the effects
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
