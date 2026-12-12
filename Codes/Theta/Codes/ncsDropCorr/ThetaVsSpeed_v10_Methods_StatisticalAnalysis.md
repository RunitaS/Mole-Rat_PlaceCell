# Theta frequency and power vs. running speed: Methods and Statistical analysis

Analysis script: `ThetaVsSpeed_v10_Ferret_Mobility.py`, Regrid theta-bin mapping
(results in `Results/ThetaVsSpeed/Mobility_v6_ACGThetaFilt/Regrid`).

| Figure | Output file |
|---|---|
| Theta frequency vs. speed slope (per file) | `Fig3_file_slopes_Frequency.png` |
| Theta power (dB) vs. speed slope (per file) | `Fig3_file_slopes_PowerdB.png` |
| Individual-file correlations (% of files) | `IndividualCorrel_PercentPositive.png` |
| Theta frequency vs. speed, mixed model | `ThetaFrequency_vs_Speed_MixedModel.png` |
| Theta power (dB) vs. speed, mixed model | `ThetaPower_dB_vs_Speed_MixedModel.png` |

---

## Methods

### Data set and units of analysis

LFP recordings came from four animals (Fa8477, Fa1059, Fa23BD and Fa5834). All arenas (circular, linear
and open field) and all session types were pooled. A *recording session* is the set of LFP channels
recorded at the same time. These channels share one position-tracking file. Some sessions held bit-identical copies of one channel. A copy had the same ADBitVolts value, record timestamps, valid-sample counts and samples as another channel, and only the first channel of each set was analysed. The data set held 219 unique LFP channels (hereafter *files*) from 81 recording sessions:

| Animal | Files | Sessions |
|---|---|---|
| Fa8477 | 28 | 14 |
| Fa1059 | 87 | 29 |
| Fa23BD | 99 | 33 |
| Fa5834 | 5 | 5 |

Each session contributed 1 to 3 files: 62 sessions had 3, 14 had 2 and 5 had 1.

### LFP loading and preprocessing

Signals were recorded with a Neuralynx system at 32 kHz (`.ncs` files). Each file was rebuilt on a uniform time grid from each record's timestamp and its number of valid samples. This stops partially filled records from shifting the signal in time. Gaps of up to 1 s were filled by linear interpolation. Samples were converted to µV with the `ADBitVolts` value in each file's header.

The trace was then resampled to 1 kHz (polyphase resampling with an anti-aliasing filter). Mains
noise was removed with zero-phase IIR notch filters at 50, 100, 150 and 200 Hz (Q = 30). The trace
was linearly detrended and low-pass filtered at 100 Hz (4th-order Butterworth, zero phase). For the
theta signal, this cleaned trace was band-pass filtered at 3–7 Hz (5th-order Butterworth,
second-order sections, applied forward and backward). The first and last 0.25 s were discarded to
remove filter edge effects.

**Amplifier saturation.** Clipped samples were found on the raw 32 kHz trace before any filtering. A
sample counted as clipped when its absolute value was within 1.5 ADC steps of the amplifier input
range, which was read from each file's header (1000 or 1500 µV). Filtering spreads clipping edges
into nearby samples, so each clipped run was extended by 0.2 s on both sides. Every time bin (see
below) that overlapped an extended run was removed. Clipped samples occurred in 50 of the 219 files,
and 0.49 % of time bins were removed (3,210 of 649,972).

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
midpoint, and trough-to-trough intervals were treated the same way. Both series were linearly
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

### Time bins

The LFP and speed were divided into non-overlapping 0.25 s time bins. For each bin, the analysis
took the median instantaneous frequency, the median instantaneous power and the median speed of the
tracking frames in that bin. Bins with no speed or power value were discarded. The bins were aligned
to the 1 s epochs of the theta classification below, so each epoch held exactly four bins and no
bin spanned two epochs.

### Theta-epoch selection

Only time bins in theta epochs were analysed. Each file was divided into non-overlapping 1 s epochs
from its first sample. Each epoch was classified with the autocorrelogram method of Dunn et al.
(2022; Supplementary Fig. 5).

For this step, the LFP was cleaned as described above, with one addition before the 100 Hz low-pass
filter: samples more than 3 scaled median absolute deviations (MAD) from a 0.4 s moving median were
replaced by linear interpolation. A copy of this trace was band-pass filtered at 1–20 Hz (4th-order
Butterworth, zero phase).

The mean of each epoch was subtracted, and its autocorrelogram was normalised to 1 at zero lag. This
autocorrelogram was compared with those of reference sinusoids from 1 to 20 Hz in 0.1 Hz steps. The
comparison used the Euclidean distance divided by the norm of each reference autocorrelogram. The
frequency of the closest reference was the epoch's frequency. Epochs with a frequency from 3 to 7 Hz
were classed as theta, and all others as non-theta. No threshold was applied to the distance itself.

Some epochs were rejected before classification and received no label: those that contained a
partially filled `.ncs` record, those within 0.2 s of a clipped sample, those with a robust
peak-to-peak amplitude z-score above 5 (median/MAD across the file's epochs), and those without a
valid speed. Bins in unlabelled epochs were kept, except where the saturation rule above had already
removed them. All bins in non-theta epochs were removed.

Of 158,341 classified epochs, 98,908 (62.5 %) were theta. The filter removed 36.7 % of time bins
(237,691 of 646,981), leaving 409,290 bins.

### Immobility exclusion

Time bins with a running speed below 4 cm/s were classed as immobility (42.6 % of the theta bins
kept). They were excluded from all model fits.

### Theta power normalisation (dB)

Theta power was expressed in decibels relative to a speed baseline in each file (Cohen, 2014). The
baseline B was the median power of the file's theta bins with running speed from 4 to 7 cm/s
(4 ≤ speed < 7). Each time bin's power P was converted to PowerdB = 10·log₁₀(P / B). This removes
differences in absolute power between files, such as those caused by electrode position or
impedance, so that files are compared on the change in power with speed. Every file had baseline
bins: a median of 71 s per file (range 9–259 s).

### Speed binning

Time bins were grouped into 4 cm/s speed bins starting at 0: [4, 8), [8, 12), … cm/s. For each file
and speed bin, the representative frequency or dB power was the median over the time bins in that
speed bin. The predictor was the centre of the speed bin (6, 10, 14, … cm/s). These per-bin values
were the input to all the statistics below.

---

## Statistical analysis

### Pooled relationship: linear mixed model

The relationship between theta and speed across all data was estimated with a linear mixed model
with a random intercept for each file:

  value ~ speed + (1 | file)

`value` was the median theta frequency (Hz) or dB power of a speed bin, and `speed` was the centre of
that bin. The input was every mobile speed bin of every file, with no upper speed limit: n = 2,302
speed bins from 219 files and four animals.

The model was fitted by restricted maximum likelihood (REML) with `statsmodels` MixedLM. The fixed
slope was tested against zero with a two-sided Wald z-test and is reported with its standard error
and 95 % confidence interval. The fitted line shows the fixed effect, and its band shows the 95 %
confidence interval from the covariance of the fixed effects. Each file's immobility bin (0–4 cm/s,
219 points) is shown in grey and was not part of the fit.

### Per-file regressions

Each file's slope was estimated as in Dunn et al. (2022, Fig. 3). Only mobile time bins
(≥ 4 cm/s) were used. Speeds above the file's 90th percentile of mobile speed were discarded, so
that a few fast, sparsely sampled bins did not dominate the fit. The remaining time bins were
reduced to 4 cm/s speed-bin medians as above.

An ordinary least-squares (OLS) regression of the median value on the speed-bin centre was fitted
for each file with `scipy.stats.linregress`. This gave the slope β₁ (Hz per cm/s, or dB per cm/s)
and a two-sided t-test of β₁ = 0 (df = number of speed bins − 2). Files with fewer than three speed
bins were not fitted. This applied to 3 files, all from one Fa23BD session. The regressions
therefore covered 216 files from 80 sessions, with a median of 5 speed bins per fit (range 3–11).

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
   its standard error were then scaled back, so z and p were unaffected. For dB power, the
   between-session variance was estimated at zero (the lower boundary). That model therefore
   reduces to the test with files treated as independent.

Slopes are summarised as mean ± SEM across files. The per-animal means of the file slopes (black
bars) are descriptive and were not tested.

### Proportions of speed-modulated files

Each fitted file was put into one of four classes by the sign of its own slope and its own
significance (p < 0.05 / k): positive and significant, positive and n.s., negative and n.s., or
negative and significant. Percentages are given over the fitted files (n = 216). The 3 files that
were not fitted are left out of the denominator. Percentages are shown for all files together and
for each animal. The proportions are descriptive, and no statistical comparison between animals was
made.

### Significance level and software

The significance level was α = 0.05 (Bonferroni-corrected for the per-file tests, as described
above). The analyses were run in Python 3.13 with NumPy 2.4, SciPy 1.18, pandas 2.3,
statsmodels 0.15 and matplotlib 3.11.

---

## References

- Cohen, M. X. (2014). *Analyzing Neural Time Series Data: Theory and Practice*, ch. 18. MIT Press.
- Dunn, S. L. S., Town, S. M., Bizley, J. K. & Bendor, D. (2022). Behaviourally modulated
  hippocampal theta oscillations in the ferret persist during both locomotion and immobility.
  *Nature Communications* 13, 5905. Code: https://github.com/slsdunn/theta-paper-code
