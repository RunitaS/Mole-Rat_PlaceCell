# Theta frequency and power vs. running speed and acceleration: Methods and Statistical analysis

Analysis scripts:

- **Speed:** `ThetaVsSpeed_v12_Ferret_Mobility.py`. Results are in
  `Results/ThetaVsSpeed/Mobility_v9_DunnFig3`.
- **Acceleration and deceleration:** `ThetaVsAcc_v5.py`. Results are in
  `Results/ThetaVsAcc_ACGTheta_v3_DunnFig3`, with the acceleration-only and deceleration-only
  analyses in the subfolders `Acc/` and `Decel/`. They were computed from the per-time-bin table
  saved by `ThetaVsAcc_v4.py` (`Results/ThetaVsAcc_ACGTheta_v2/ThetaVsAcc_out.parquet`), which has
  the same preprocessing (`StndAln_ThetaVsAcc_DunnFig3.py`).

Both scripts use the same LFP preprocessing, theta-epoch selection, time bins, theta estimates and
running speed. They differ only in the predictor. Both use the per-file regression of Dunn et al.
(2022, Fig. 3).

The output files have the same names in both folders:

| Figure | Output file |
|---|---|
| Every file in one plot (theta frequency and power) | `DunnFig3_AllFiles.png` |
| The same, one panel per animal | `DunnFig3_AllFiles_ByAnimal.png` |
| One file (as Dunn et al. 2022, Fig. 3c,d) | `DunnFig3/PerFile/<file>.png` |
| Theta frequency slope (per file) and group tests | `FileSlopes_Frequency.png` |
| Theta power (dB) slope (per file) and group tests | `FileSlopes_PowerAbsdB.png` |
| % of files per slope class | `IndividualCorrel_PercentPositive.png` |
| Files significant for both frequency and power | `IndividualCorrel_BothSignificant.png` |
| Sessions with all files significant | `IndividualCorrel_AllFilesSignificant.png` |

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
discarded (70 bins, leaving 395,482).

Acceleration was signed: speeding up was positive and slowing down negative. Across mobile bins,
the 5th, 50th and 95th percentiles of acceleration were −33.9, −0.6 and 34.7 cm/s². Acceleration
and speed were almost uncorrelated across mobile bins (Pearson r = 0.02).

### Immobility exclusion

Time bins with a running speed below 4 cm/s were classed as immobility (42.9 % of the theta bins
kept). They were excluded from all fits in both analyses.

### Theta power in decibels

Theta power was converted to decibels relative to 1 µV²: PowerdB = 10·log₁₀(*P* / 1 µV²), as in
Dunn et al. (2022). Every slope in this analysis is estimated within one file. A per-file
normalisation, such as a baseline in dB, only shifts all of a file's values by the same amount, so
it would not change any slope or p-value.

---

## Statistical analysis

Speed and acceleration were analysed with the same procedure. It follows Dunn et al. (2022,
Fig. 3), where each LFP channel is fitted on its own. The table below lists the only steps that
differ between the two predictors.

### Step 1: regression for each file

For each file and each measure (theta frequency in Hz, theta power in dB):

1. **Select time bins.** Only mobile time bins (speed ≥ 4 cm/s) were used. Within each file, bins
   at extreme values of the predictor were then removed (see table), so that a few sparsely sampled
   bins did not dominate the fit.
2. **Bin the predictor.** The remaining time bins were grouped into predictor bins (see table). For
   each predictor bin, the median frequency or power and the median predictor value were taken.
3. **Fit a line.** An ordinary least-squares regression was fitted through these bin medians with
   `scipy.stats.linregress`. The response was the median frequency or power of each bin, and the
   predictor was the bin's median speed or acceleration. The fit gave the slope β₁, R² and a
   two-sided t-test of β₁ = 0 (df = number of bins − 2). Files with fewer than three bins were not
   fitted.

|  | Speed | Acceleration |
|---|---|---|
| Time bins removed in each file | speeds above the file's 90th percentile of mobile speed | accelerations below the file's 5th or above its 95th percentile of mobile acceleration (median cut −28.9 to 29.3 cm/s²) |
| Predictor bins | 5 cm/s, starting at 4 cm/s: [4, 9), [9, 14), … | 4 cm/s², centred on 0: [−2, 2), [2, 6), [−6, −2), … |
| Slope unit | Hz or dB per cm/s | Hz or dB per cm/s² |
| Files fitted | 208 of 219, from 79 sessions | 219 of 219, from 81 sessions |
| Bins per fit, median (range) | 4 (3–9) | 15 (9–28) |

For speed, 11 Fa23BD files from 5 sessions were not fitted. Their 90th-percentile speed was low, so
fewer than three speed bins remained. The 4 cm/s mobility threshold is lower than the one used by
Dunn et al. (2022). With their threshold, most of our files would have had fewer than three speed
bins.

### Step 2: significance of each file

Following Dunn et al. (2022), the threshold was Bonferroni-corrected over the channels recorded at
the same time. A file was significant if its slope p < 0.05 / k, where k is the number of fitted
files in its session (k = 1–3).

### Step 3: tests across files

The per-file slopes were tested against zero in two ways:

1. **Files as independent observations:** a two-sided one-sample t-test and a two-sided Wilcoxon
   signed-rank test.
2. **Files nested in sessions:** files from one session share the same running trace and behaviour.
   A linear mixed model of the slopes, β₁ ~ 1 + (1 | session), was therefore fitted by restricted
   maximum likelihood (`statsmodels` MixedLM). Its intercept was tested against zero with a
   two-sided Wald z-test. For numerical stability, the slopes were divided by their standard
   deviation before fitting. The estimate and its standard error were then scaled back, so z and p
   were unaffected.

Slopes are summarised as mean ± SD across files, as in Dunn et al. (2022), overall and for each
animal. The slope figures also give the mean ± SEM. The per-animal means are descriptive and were
not compared statistically. Dunn et al. (2022) reported the per-channel fits and the mean ± SD only;
the tests in this step are an addition.

### Step 4: counts of modulated files and sessions

These counts are descriptive:

- **Slope classes.** Each fitted file was put into one of four classes by the sign of its own slope
  and its own significance: positive and significant, positive and n.s., negative and n.s., or
  negative and significant. Percentages are given over the fitted files, for all files together and
  for each animal. Files that were not fitted are left out of the denominator.
- **Both measures significant.** The number of files significant for both frequency and power,
  split into both slopes positive, both negative, or opposite signs.
- **All files of a session significant.** The number of sessions in which every fitted file was
  significant, split by sign. The denominator is all 81 analysed sessions.

### Acceleration and deceleration analysed separately

The acceleration analysis was repeated on two subsets of time bins. The 5th–95th percentile cut was
applied first, on the signed acceleration. The remaining time bins were then split:

- **acceleration:** *a* ≥ 2 cm/s² (bins centred at 4, 8, 12, … cm/s²);
- **deceleration:** *a* < −2 cm/s² (bins centred at −4, −8, … cm/s²).

Time bins in the bin around zero ([−2, 2) cm/s², near-constant speed) were in neither subset. In
both subsets the predictor was the magnitude |*a*|. A positive slope in the deceleration subset
therefore means that theta frequency or power rose with harder braking, the same reading as in the
acceleration subset. All 219 files were fitted in both subsets, with a median of 7 bins per fit
(range 4–13 for acceleration, 4–14 for deceleration). Steps 1–4 were otherwise unchanged.

### Figures

- **Per file** (`DunnFig3/PerFile`, as Dunn et al. 2022, Fig. 3c,d): each 0.25 s time bin is a dot
  (black if used in the fit, grey if immobile). Boxes show each predictor bin's median and
  interquartile range, with whiskers at the 9th and 91st percentiles. The pink line is the
  regression, with β₁, R² and p above the panel.
- **All files** (`DunnFig3_AllFiles`): the time bins of every file, coloured by animal, and one
  regression line per file. Lines of significant files have a black outline.

---

## Significance level and software

The significance level was α = 0.05. Per-file tests were Bonferroni-corrected over the fitted files
of a session (0.05 / k) in both analyses. The analyses were run in Python 3.13 with NumPy 2.4,
SciPy 1.18, pandas 2.3, statsmodels 0.15 and matplotlib 3.11.

---

## References

- Dunn, S. L. S., Town, S. M., Bizley, J. K. & Bendor, D. (2022). Behaviourally modulated
  hippocampal theta oscillations in the ferret persist during both locomotion and immobility.
  *Nature Communications* 13, 5905. Code: https://github.com/slsdunn/theta-paper-code
