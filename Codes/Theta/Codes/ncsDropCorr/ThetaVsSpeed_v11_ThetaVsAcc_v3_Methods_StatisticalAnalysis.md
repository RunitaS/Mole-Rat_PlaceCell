# Theta frequency and power vs. running speed and acceleration: Methods and Statistical analysis

Analysis scripts:

- **Speed:** `ThetaVsSpeed_v11_Ferret_Mobility.py`. Results are in
  `Results/ThetaVsSpeed/Mobility_v8_ACGTheta_v2`.
- **Acceleration and deceleration:** `ThetaVsAcc_v3.py`. Results are in
  `Results/ThetaVsAcc_ACGTheta_v2`, with the acceleration-only and deceleration-only analyses in
  the subfolders `Acc/` and `Decel/`.

Both scripts use the same LFP preprocessing, theta-epoch selection, time bins, theta estimates and
running speed. They differ only in the predictor.

| Figure | Speed output file | Acceleration output file |
|---|---|---|
| Theta frequency slope (per file) | `Fig3_file_slopes_Frequency.png` | `Fig3_file_slopes_Frequency.png` |
| Theta power (dB) slope (per file) | `Fig3_file_slopes_PowerdB.png` | `Fig3_file_slopes_PowerdB.png` |
| Individual-file correlations (% of files) | `IndividualCorrel_PercentPositive.png` | `IndividualCorrel_PercentPositive_dB.png` |
| Theta frequency, mixed model | `ThetaFrequency_vs_Speed_MixedModel.png` | `ThetaFrequency_vs_Acc_MixedModel.png` |
| Theta power (dB), mixed model | `ThetaPower_dB_vs_Speed_MixedModel.png` | `ThetaPower_dB_vs_Acc_MixedModel.png` |
| Acceleration slope with and without speed in the model | – | `SpeedControlled_AccSlopes.png` |

The acceleration figures are produced three times: in the main folder (all mobile time bins), in
`Acc/` (acceleration only) and in `Decel/` (deceleration only).

---

## Methods

### Data set and units of analysis

LFP recordings came from four animals (Fa8477, Fa1059, Fa23BD and Fa5834). All arenas (circular,
linear and open field) and all session types were pooled. A *recording session* is the set of LFP
channels recorded at the same time. These channels share one position-tracking file.

Some sessions held bit-identical copies of one channel. A copy had the same ADBitVolts value, record
timestamps, valid-sample counts and samples as another channel. Only the first channel of each set
was analysed. The data set held 219 unique LFP channels (hereafter *files*) from 81 recording
sessions:

| Animal | Files | Sessions |
|---|---|---|
| Fa8477 | 28 | 14 |
| Fa1059 | 87 | 29 |
| Fa23BD | 99 | 33 |
| Fa5834 | 5 | 5 |

Each session contributed 1 to 3 files: 62 sessions had 3, 14 had 2 and 5 had 1.

### LFP loading and preprocessing

Signals were recorded with a Neuralynx system at 32 kHz (`.ncs` files). Each file was rebuilt on a
uniform time grid from each record's timestamp and its number of valid samples. This stops partially
filled records from shifting the signal in time. Gaps of up to 1 s were filled by linear
interpolation. Samples were converted to µV with the `ADBitVolts` value in each file's header.

The trace was then resampled to 1 kHz (polyphase resampling with an anti-aliasing filter). Mains
noise was removed with zero-phase IIR notch filters at 50, 100, 150 and 200 Hz (Q = 30). These steps
were run once per file and the result was saved, so both analyses and the theta-epoch classification
below used the same trace.

For the theta estimates, the trace was linearly detrended and low-pass filtered at 100 Hz
(4th-order Butterworth, zero phase). It was then band-pass filtered at 3–7 Hz (5th-order
Butterworth, second-order sections, applied forward and backward). The first and last 0.25 s were
discarded to remove filter edge effects.

**Amplifier saturation.** Clipped samples were found on the raw 32 kHz trace before any filtering. A
sample counted as clipped when its absolute value was within 1.5 ADC steps of the amplifier input
range, which was read from each file's header (1000 or 1500 µV). Filtering spreads clipping edges
into nearby samples, so each clipped run was extended by 0.2 s on both sides. Clipped samples
occurred in 50 of the 219 files.

Every 1 s epoch that overlapped an extended run was rejected by the theta-epoch selection below.
Every time bin that overlapped an extended run was also to be removed. Because those epochs were
already gone, this second rule removed no further bins.

### Instantaneous theta frequency and power

Instantaneous theta frequency and power came from the peak–trough interpolation method of Dunn et
al. (2022), using a Python port of their published MATLAB code. Peaks and troughs of the
theta-filtered signal were detected with a hysteresis rule. An extremum was accepted only after the
signal had moved away from it by 0.25 × the median absolute amplitude of the filtered trace.

The extrema were then cleaned. Peaks below zero and troughs above zero were discarded. Two
consecutive extrema of the same type were resolved in one of two ways. If the signal did not cross
zero between them, the weaker one was dropped. Otherwise the missed extremum of the opposite type
was inserted between them.

Each peak-to-peak interval gave one frequency estimate (1 / interval), placed at the interval's
midpoint. Trough-to-trough intervals were treated the same way. Both series were linearly
interpolated to every sample, and their mean was the instantaneous frequency. Peak and trough
amplitudes were also interpolated to every sample. The amplitude envelope was the mean of their
absolute values, and instantaneous power was the squared envelope (µV²).

### Running speed

Animal position (cm) was read from the tracking file of each session, which uses the same clock as
the LFP. A tracking artefact was a frame whose jump from the previous valid frame implied a speed
above 90 cm/s. Such frames were removed iteratively, and their positions were replaced by linear
interpolation. The x and y traces were smoothed with a Gaussian kernel (σ = 1 frame). Running speed
was the displacement between consecutive frames divided by the time between them. Only frames
inside the time window of the trimmed LFP were used.

### Theta-epoch selection

Only theta epochs were analysed. Each file was divided into non-overlapping 1 s epochs, starting at
its first sample (162,549 epochs in total). Each epoch was classified with the autocorrelogram
method of Dunn et al. (2022; Supplementary Fig. 5). This classification was used only to decide
which epochs to keep. Frequency, power, speed and acceleration came from the pipeline described in
the other sections.

For the classification, the preprocessed 1 kHz trace was linearly detrended. Samples more than 3
scaled median absolute deviations (MAD) from a 0.4 s moving median were replaced by linear
interpolation. The trace was then low-pass filtered at 100 Hz (4th-order Butterworth, zero phase). A
copy of this trace was band-pass filtered at 1–20 Hz (4th-order Butterworth, zero phase) for the
autocorrelograms.

Epochs were rejected before classification if they met any of these conditions:

- they contained a partially filled `.ncs` record;
- they overlapped a clipped run extended by 0.2 s (see Amplifier saturation);
- their peak-to-peak amplitude had a robust z-score above 5. The z-score was
  0.6745 × (x − median) / MAD, with the median and MAD taken over the file's epochs that passed the
  first two checks;
- they had no valid running speed.

These steps rejected 4,208 epochs.

For each remaining epoch, the mean was subtracted and its autocorrelogram was normalised to 1 at
zero lag. This autocorrelogram was compared with those of reference sinusoids from 1 to 20 Hz in
0.1 Hz steps. The comparison used the Euclidean distance divided by the norm of each reference
autocorrelogram. The frequency of the closest reference was the epoch's frequency. Epochs with a
frequency from 3 to 7 Hz (inclusive) were classed as theta, and all others as non-theta. No
threshold was applied to the distance itself.

Of the 158,341 classified epochs, 98,908 (62.5 %) were theta and 59,433 were non-theta. Only the
theta epochs were kept, 60.8 % of all epochs. Non-theta epochs and epochs rejected before
classification were both removed.

### Time bins

The LFP and speed were divided into non-overlapping 0.25 s time bins on the same grid as the 1 s
epochs. Bin *b* began at the file's first sample plus 0.25·*b* s, so each epoch held exactly four
bins and no bin spanned two epochs. For each bin, the analysis took three medians: of the
instantaneous frequency, of the instantaneous power, and of the speed of the tracking frames in
that bin.

Only the bins of theta epochs were kept: 4 × 98,908 = 395,632 bins. Bins with no speed or power
value were discarded (80 bins), leaving 395,552 bins.

### Running acceleration (acceleration analysis only)

Acceleration was the central difference of the binned speed:
*a*ᵢ = (*v*ᵢ₊₁ − *v*ᵢ₋₁) / (2 × 0.25 s), in cm/s². The difference was one-sided at the first and
last bin of a file. It was computed on the complete grid of 0.25 s bins of each file, before the
theta bins were selected. A theta bin next to a non-theta bin therefore kept its true central
difference. Bins where a neighbouring bin had no speed value had no defined acceleration and were
discarded (**[TBD]** bins).

Acceleration was signed: speeding up was positive and slowing down negative. Across mobile bins,
the 5th, 50th and 95th percentiles of acceleration were **[TBD]** cm/s².

### Immobility exclusion

Time bins with a running speed below 4 cm/s were classed as immobility (42.9 % of the theta bins
kept). They were excluded from all model fits in both analyses.

### Theta power normalisation (dB)

Theta power was expressed in decibels relative to a speed baseline in each file (Cohen, 2014). The
baseline B was the median power of the file's theta bins with running speed from 4 to 7 cm/s
(4 ≤ speed < 7). Each time bin's power P was converted to PowerdB = 10·log₁₀(P / B). This removes
differences in absolute power between files, such as those caused by electrode position or
impedance, so that files are compared on the change in power.

The same speed baseline was used in the acceleration analysis, so a time bin has the same dB value
in both analyses. Every file had baseline bins: a median of 68 s per file (range 9–255 s).

---

## Statistical analysis: theta vs. running speed

### Speed binning

Time bins were grouped into 4 cm/s speed bins starting at 0: [4, 8), [8, 12), … cm/s. For each file
and speed bin, the representative frequency or dB power was the median over the time bins in that
speed bin.

### Pooled relationship: linear mixed model

The relationship between theta and speed across all data was estimated with a linear mixed model
with a random intercept for each file:

  value ~ speed + (1 | file)

`value` was the median theta frequency (Hz) or dB power of a speed bin. `speed` was the centre of
that bin (6, 10, 14, … cm/s). The input was every mobile speed bin of every file, with no upper
speed limit: n = 2,235 speed bins from 219 files and four animals.

The model was fitted by restricted maximum likelihood (REML) with `statsmodels` MixedLM. The fixed
slope was tested against zero with a two-sided Wald z-test. It is reported with its standard error
and 95 % confidence interval. The fitted line shows the fixed effect, and its band shows the 95 %
confidence interval from the covariance of the fixed effects. Each file's immobility bin (0–4 cm/s,
219 points) is shown in grey and was not part of the fit.

### Per-file regressions

Each file's slope was estimated as in Dunn et al. (2022, Fig. 3). Only mobile time bins
(≥ 4 cm/s) were used. Speeds above the file's 90th percentile of mobile speed were discarded, so
that a few fast, sparsely sampled bins did not dominate the fit. The remaining time bins were
reduced to 4 cm/s speed-bin medians as above.

For each file, an ordinary least-squares (OLS) regression was fitted with
`scipy.stats.linregress`. The response was the median frequency or dB power of each speed bin. The
predictor was the median speed of the time bins in that speed bin. The fit gave the slope β₁ (Hz
per cm/s, or dB per cm/s) and a two-sided t-test of β₁ = 0 (df = number of speed bins − 2).

Files with fewer than three speed bins were not fitted. This applied to 3 files, all from one Fa23BD
session. The regressions therefore covered 216 files from 80 sessions, with a median of 5 speed bins
per fit (range 3–11).

Following Dunn et al. (2022), the threshold for a significant file was Bonferroni-corrected over the
channels recorded at the same time. A file was significant if its slope p < 0.05 / k, where k is
the number of fitted files in its session (k = 1–3).

### Group-level tests of the per-file slopes

The per-file slopes were tested against zero in two ways:

1. **Files as independent observations:** a two-sided one-sample t-test and a two-sided Wilcoxon
   signed-rank test (normal approximation) on the 216 slopes.
2. **Files nested in sessions:** files from one session share the same running-speed trace and
   behaviour. A linear mixed model of the slopes, β₁ ~ 1 + (1 | session), was therefore fitted by
   REML. Its intercept was tested against zero with a two-sided Wald z-test. For numerical
   stability, the slopes were divided by their standard deviation before fitting. The estimate and
   its standard error were then scaled back, so z and p were unaffected.

Slopes are summarised as mean ± SEM across files. The per-animal means of the file slopes (black
bars) are descriptive and were not tested.

### Proportions of speed-modulated files

Each fitted file was put into one of four classes by the sign of its own slope and its own
significance (p < 0.05 / k): positive and significant, positive and n.s., negative and n.s., or
negative and significant. Percentages are given over the fitted files (n = 216). The 3 files that
were not fitted are left out of the denominator. Percentages are shown for all files together and
for each animal. The proportions are descriptive, and no statistical comparison between animals was
made.

---

## Statistical analysis: theta vs. running acceleration

All tests in this part use mobile time bins only (speed ≥ 4 cm/s).

### Acceleration binning

Time bins were grouped into 4 cm/s² acceleration bins centred on 0. The bin [−2, 2) cm/s² had
centre 0, [2, 6) had centre 4, [−6, −2) had centre −4, and so on. Bin *k* covered
[(*k* − 0.5)·4, (*k* + 0.5)·4) cm/s². For each file and acceleration bin, the representative
frequency or dB power was the median over the time bins in that bin.

### Pooled relationship: linear mixed model

The pooled model had the same form as for speed:

  value ~ acceleration + (1 | file)

`value` was the median theta frequency or dB power of an acceleration bin, and `acceleration` was
the centre of that bin. The input was every acceleration bin of every file visited during mobile
time bins: n = **[TBD]** acceleration bins from **[TBD]** files. Fitting, testing and plotting
followed the speed model. The acceleration bins of immobile time bins are shown in grey and were not
part of the fit.

### Controlling for speed

Acceleration and speed are correlated: an animal can only slow down from a higher speed, and most
speeding up happens at low speeds. An effect of acceleration could therefore reflect speed. To
separate the two, both entered one model:

  value ~ acceleration + speed + (1 | file)

This model was fitted on two-dimensional bins. For each file, the time bins were grouped by 4 cm/s
speed bin ([4, 8), [8, 12), …) and 4 cm/s² acceleration bin (as above). The median value of each
visited cell was the response, and the two bin centres were the predictors. Fitting and tests were
as for the pooled model.

The acceleration slope of this model is shown next to the slope of the acceleration-only model.
The Pearson correlation between acceleration and speed is reported in two forms: across mobile time
bins, and across the two-dimensional cells.

### Per-file regressions

For each file, an OLS regression was fitted as for speed, with three differences:

- No percentile cut was applied, so every mobile acceleration bin was used.
- The predictor was the median acceleration of the time bins in each acceleration bin.
- Significance was decided by the Benjamini–Hochberg false discovery rate. The p-values of all
  fitted files were corrected together for each measure, and a file was significant if q < 0.05.

Files with fewer than three acceleration bins were not fitted. The regressions covered **[TBD]**
files from **[TBD]** sessions. The group-level tests of the per-file slopes (t-test, Wilcoxon test
and β₁ ~ 1 + (1 | session)) were the same as for speed. In the per-file slope figures, significant
files have a black outline.

### Proportions of acceleration-modulated files

The percentages of files in each class come from a second set of per-file regressions with a
stricter rule for including bins. An acceleration bin was used only if it held at least 5 s of
data (20 time bins), and files with fewer than three such bins were not fitted. This drops thinly
sampled bins, such as rare extreme accelerations and tracking artefacts.

Significance used the Benjamini–Hochberg rule above (q < 0.05 over the fitted files, per measure).
Each fitted file was classed by its slope sign and significance into the four classes used for
speed. Percentages are given over the fitted files (**[TBD]** of 219), for all files together and
for each animal. They are descriptive.

### Acceleration and deceleration analysed separately

Every analysis in this section was repeated on two subsets of time bins:

- **acceleration:** *a* ≥ 2 cm/s², acceleration bins centred at 4, 8, 12, … cm/s²;
- **deceleration:** *a* < −2 cm/s², bins centred at −4, −8, … cm/s².

Time bins in the bin around zero ([−2, 2) cm/s², near-constant speed) were in neither subset. In
both subsets the predictor was the magnitude |*a*|. A positive slope in the deceleration subset
therefore means that theta frequency or power rose with harder braking, the same reading as in the
acceleration subset. Binning, bin-inclusion rules, power measures and tests were as described
above.

---

## Significance level and software

The significance level was α = 0.05. Per-file tests were corrected as described: Bonferroni over
the files of a session for speed, and Benjamini–Hochberg across files for acceleration. The analyses
were run in Python 3.13 with NumPy 2.4, SciPy 1.18, pandas 2.3, statsmodels 0.15 and
matplotlib 3.11.

---

## References

- Cohen, M. X. (2014). *Analyzing Neural Time Series Data: Theory and Practice*, ch. 18. MIT Press.
- Dunn, S. L. S., Town, S. M., Bizley, J. K. & Bendor, D. (2022). Behaviourally modulated
  hippocampal theta oscillations in the ferret persist during both locomotion and immobility.
  *Nature Communications* 13, 5905. Code: https://github.com/slsdunn/theta-paper-code
