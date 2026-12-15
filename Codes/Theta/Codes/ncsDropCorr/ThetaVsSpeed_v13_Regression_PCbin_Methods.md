# Theta frequency and power vs. running speed: per-file regression and place-cell binned correlation

Analysis script: `ThetaVsSpeed_v13_RegCorrected.py`. The same analyses on the saved v12 per-time-bin
table are run by `StndAln_ThetaVsSpeed_RegCorr.py`, which writes to
`Results/ThetaVsSpeed/Mobility_v9_DunnFig3/RegCorr`. A full v13 run writes to
`Results/ThetaVsSpeed/Mobility_v10_RegCorrected`.

This document covers two analyses of the same data:

1. **Per-file regression** (Dunn et al. 2022, Fig. 3 method, with weighted least squares).
2. **Place-cell binned correlation (PC_bin)**: the binned speed score of `PlaceCell_Main_v22.py`,
   a weighted Pearson correlation.

The place-cell continuous method (PC_cont) is also run by the script, but is not used and is not
described here.

---

## 1. Input data (shared by both analyses)

- **Unit of analysis: the .ncs file.** One LFP channel of one recording. Copies of the same
  signal are dropped, leaving 219 files from four animals (Fa8477, Fa1059, Fa23BD, Fa5834).
- **Recording (session):** the folder whose files were recorded together. It is used for the
  Bonferroni correction and as the grouping factor in the mixed model.
- **Time bins:** each file is divided into 0.25 s time bins. Each bin holds:
  - **Frequency:** the median instantaneous theta frequency (Hz) from the peak–trough method of
    Dunn et al. (2022).
  - **Power:** the median instantaneous theta power (µV²).
  - **PowerAbsdB:** 10·log10(Power), dB re 1 µV².
  - **Speed:** running speed (cm/s) from the cleaned tracking position.
- **Rows kept:** only time bins inside ACG-defined theta epochs. Bins touching ADC saturation are
  removed.

---

## 2. Analysis 1: per-file regression (Dunn et al. 2022 Fig. 3 method, WLS)

**Measures:** theta frequency (Hz) and theta power (dB re 1 µV²).

### 2.1 Steps, for each file and each measure

1. **Moving epochs.** Keep time bins with speed ≥ 4 cm/s. Of those, keep bins with speed ≤ the
   file's own 90th percentile of moving speed; faster bins are left out. Bins < 4 cm/s are
   immobile and are not fitted.
2. **Speed bins.** Group the kept time bins into 5 cm/s bins starting at the mobility cut:
   [4, 9), [9, 14), [14, 19), … cm/s.
3. **One point per speed bin:**
   - y = median of the measure over the bin's time bins;
   - x = median speed of the bin's time bins;
   - n = number of time bins (epochs) in the bin.
4. **Fit.** The file is fitted if it has ≥ 3 speed bins with at least two different x values.
   Otherwise it is "Not fitted" and is left out of all counts and percentages.
5. **Weighted least-squares line** through the bin points, weight wᵢ = nᵢ:
   - x̄_w = Σwᵢxᵢ / Σwᵢ and ȳ_w = Σwᵢyᵢ / Σwᵢ (weighted means)
   - β₁ = Σwᵢ(yᵢ − ȳ_w)(xᵢ − x̄_w) / Σwᵢ(xᵢ − x̄_w)²
   - β₀ = ȳ_w − β₁·x̄_w

   With all weights equal to 1 these are the ordinary least-squares formulas (Chatterjee & Hadi,
   eq. 2.14–2.15). The weights follow Chatterjee & Hadi §7.2.2: a bin's median is based on nᵢ
   epochs, so its variance is proportional to 1/nᵢ and its weight to nᵢ. A bin with few epochs
   therefore pulls the line less than a full one.
6. **Slope test.**
   - Residual variance: σ̂² = Σwᵢeᵢ² / (n − 2), where eᵢ = yᵢ − β₀ − β₁xᵢ and n = number of
     speed bins.
   - Standard error: s.e.(β₁) = σ̂ / √(Σwᵢ(xᵢ − x̄_w)²).
   - t = β₁ / s.e.(β₁), two-sided p from Student's t with n − 2 degrees of freedom.
7. **Goodness of fit:** R² = 1 − Σwᵢeᵢ² / Σwᵢ(yᵢ − ȳ_w)². This is the weighted R², the
   statsmodels convention. Chatterjee & Hadi (Table 7.7) instead report the unweighted R² of the
   WLS line; see section 4.
8. **Significance.** A file is significant if p < 0.05 / k, where k is the number of files of its
   recording fitted for that measure (Bonferroni, as Dunn et al.'s 0.05 / 32 channels).
9. **Class of each fitted file**, by the sign of β₁ and its significance:

   | Class | Colour |
   |---|---|
   | Positive, significant | dark red |
   | Positive, n.s. | light red |
   | Negative, n.s. | light blue |
   | Negative, significant | dark blue |

The formulas were checked against the book's worked examples: Table 2.9 (OLS) and Tables
7.4–7.7 (WLS) are reproduced exactly.

**Departures from Dunn et al. (2022):**
- Weighted, not ordinary, least squares.
- Moving = ≥ 4 cm/s (they used > 10 cm/s).
- The 90th-percentile cut is taken over the moving speeds only.
- ACG theta epochs only (they used every epoch).

### 2.2 Tables

In `DunnFig3/`:

| File | Content |
|---|---|
| `DunnFig3_fits.xlsx` | One sheet per measure, one row per file: β₁, s.e.(β₁), β₀ (`intercept`), R², p, number of speed bins, k, α = 0.05/k, significant, class, numbers of fitted / immobile / too-fast epochs, speed cut, fitted speed range. Sheet `summary`: mean ± SD of β₁ and class counts, all files and per animal. |
| `DunnFig3_speed_bins.xlsx` | Every speed bin of every file: edges, n epochs, median speed, median, quartiles, 9th / 91st percentiles. |
| `DunnFig3_summary.txt` | The `summary` sheet as text. |

### 2.3 Figures

#### Per-file figure: `DunnFig3/PerFile/<file>.png`
One figure per file (219), as in Dunn et al. Fig. 3c,d. There are two panels: theta frequency
(left) and theta power in dB (right).

- **Points:** every 0.25 s time bin of the file. Black: moving bins in the fit. Gray: bins
  < 4 cm/s, not fitted. Bins above the file's speed cut are not shown.
- **Boxes:** one per 5 cm/s speed bin, placed at the bin centre. The box spans the interquartile
  range, with a line at the median and whiskers at the 9th–91st percentiles (no outlier
  markers). Orange boxes are fitted bins; the gray box is all immobile bins, [0, 4) cm/s.
- **Pink line:** the file's WLS line, drawn from the lowest to the highest fitted bin's median
  speed.
- **Title:** β₁, R² and p. A `*` marks a significant file. A file that was not fitted shows its
  number of speed bins instead.
- **Dotted vertical line:** the 4 cm/s mobility cut.
- **y-axis:** 0.5th–99.5th percentile of the points, widened to include every box and the line.
  The number of points falling outside the axis is given in the note under the figure.
- **Figure note:** epoch counts, the speed cut, the significance threshold for this file
  (0.05/k and k).

#### Every file together: `DunnFig3_AllFiles.png`
One panel per measure (frequency, power in dB) with all 219 files.

- **Points:**
  - every fitted 0.25 s time bin of every file, in the light (pastel) colour of its animal;
  - immobile bins (< 4 cm/s) in gray.

  The points are drawn in random order so that no animal hides another.
- **Lines:** one per fitted file, the WLS line over that file's fitted speed range, in the
  saturated colour of its animal. Significant files are drawn thicker, with a black outline and
  on top.
- **Panel title:** number of fitted files, not fitted files and significant files.
- **Axes:** y = 0.5th–99.5th percentile of all points, widened to every line; x = 0 to the
  99.9th percentile of moving speed.
- **Text below:** for each measure, β₁ mean ± SD and the significant counts (+ / −), for all files
  and per animal. The method and the number of points outside the y-axis follow.

#### Every file, by animal: `DunnFig3_AllFiles_ByAnimal.png`
The same content split into a grid: rows = measures, columns = animals. Each row uses the axes of
`DunnFig3_AllFiles.png`, so the animals can be compared directly. Each panel title gives the
animal's fitted files and its significant counts (+ / −).

#### Slopes per file and group tests: `FileSlopes_Frequency.png`, `FileSlopes_PowerAbsdB.png`
One dot per fitted file: its β₁, grouped and coloured by animal, with horizontal jitter.

- **Dots:** significant files have a black outline. A black bar marks each animal's mean β₁.
- **Dashed line:** β₁ = 0.
- **Tests on the fitted files' slopes, written below** (not part of Dunn et al., who give mean
  ± SD only):
  - mean β₁ ± SEM;
  - one-sample t-test and Wilcoxon signed-rank test against 0, treating files as independent;
  - linear mixed model β₁ ~ 1 + (1 | Recording), fitted by REML. Its intercept is the mean slope,
    allowing for files of the same recording being similar. The slopes are rescaled to unit SD
    for the fit and the estimate is scaled back;
  - counts of positive slopes and of significant files.
- **Table** `FileSlopes_<measure>.xlsx`, three sheets:
  - `per_file`;
  - `per_animal`: mean, SD, n files, n recordings, n significant;
  - `group_test`: every test statistic, including the mixed model's recording and residual
    variances and whether it converged.

#### Percent of files per class: `IndividualCorrel_PercentPositive.png`
Stacked 100 % bars of the four classes:

- **Left panel:** one bar per measure, all files.
- **Right panels:** one bar per animal, for each measure.
- **Denominator:** fitted files only; not-fitted files are left out. "n =" above each bar is the
  number of fitted files.
- **Labels:** each segment shows its % and count. Segments too thin for text have the % beside
  them.
- **Text below:** for each measure, the % of files with a positive slope, significantly positive
  and significantly negative, and the number of files not fitted.

#### Files significant for both measures: `IndividualCorrel_BothSignificant.png` (+ `.xlsx`)
Only files significant for **both** frequency and power, counted by sign combination: both
positive (red), opposite signs (purple) and both negative (blue).

- **Left panel:** counts for all files; the title gives how many files are significant for both,
  out of all analysed files.
- **Right panel:** the same counts per animal; each label gives the animal's count out of its
  files.
- **Text below:** which measure was positive and which negative in the opposite-sign files.
- **Table sheets:** `per_file` (each file's β₁, p, α and class for both measures, and its
  combination) and `counts` (per animal and all files).

#### Sessions with all files significant: `IndividualCorrel_AllFilesSignificant.png` (+ `.xlsx`)
- **Unit:** the session (recording folder).
- **Rule:** for each measure, a session counts if **every one of its fitted files** is
  significant. Not-fitted files are left out of that count.
- **Bars:** one 100 % bar per measure, with the denominator being all analysed sessions.
  - The coloured part is the sessions with all files significant, split by sign: all positive
    (red), all negative (blue) or mixed (purple).
  - Within each sign, the colour gets darker with the session's number of fitted files (see the
    legend).
  - The light gray remainder is the sessions where not all files are significant.
  - The numbers in the bars are session counts.
- **Broken y-axis:** if the all-significant share is small, the y-axis is broken (marked `~`)
  between that share + 2 % and 100 %, so the thin coloured part can be read.
- **Table sheets:** `per_session`, `counts_all_sessions`, `counts_by_animal`, `counts_by_n_files`.

#### `IndividualCorrel_per_file.xlsx`
Every file's fit for both measures (`per_file`), plus class counts and percentages of fitted files
for all files (`counts_all_files`) and per animal (`counts_by_animal`).

---

## 3. Analysis 2: place-cell binned correlation (PC_bin)

This is the binned speed-modulation score of `PlaceCell_Main_v22.py` (`_compute_speed_modulation`),
applied to theta instead of firing rate. It is run per file and per measure.

**Measures:** theta frequency (Hz), theta power (dB re 1 µV²) and theta power (µV²).

### 3.1 Steps, for each file and each measure

1. **Smoothing.** Speed and the theta measure are each Gaussian-smoothed with σ = 0.3 s
   (1.2 time bins), using the place-cell NaN-safe smoother (`_smooth_1d`). The rows are theta
   epochs only, so the 0.25 s series has gaps. Smoothing is done separately within each unbroken
   run of consecutive time bins and never crosses a gap. Power in dB is smoothed as dB values.
2. **Speed range.** Keep smoothed samples with 1 < speed < 90 cm/s that have a finite smoothed
   theta value. Immobile samples above 1 cm/s are therefore included, unlike in Analysis 1.
   Files with < 3 samples, or no variation in speed or theta, are not fitted.
3. **Speed bins.** 4 cm/s bins starting at 1 cm/s: [1, 5), [5, 9), … cm/s.
   - y = median of the smoothed theta value in the bin.
   - x = the bin **centre**; Analysis 1 uses the bin's median speed instead.
   - n = number of samples in the bin.
4. **Sparse bins dropped.** A bin holding < 0.2 % of the file's in-range samples is removed. The
   file needs ≥ 3 remaining bins to be fitted.
5. **Weighted fit, weights wᵢ = nᵢ.** Same formulas as Analysis 1, section 2.1 step 5 (one shared
   function, `wls_linregress`):
   - **slope** β₁ and **intercept** β₀ of the weighted least-squares line;
   - **weighted Pearson r** = Σwᵢ(xᵢ − x̄_w)(yᵢ − ȳ_w) / √[Σwᵢ(xᵢ − x̄_w)² · Σwᵢ(yᵢ − ȳ_w)²];
   - **r²** = the weighted R²;
   - **p:** two-sided t-test of the slope, t = β₁ / s.e.(β₁), with n_bins − 2 degrees of freedom.
     This is the same test as the test of r (Chatterjee & Hadi eq. 2.32 is equivalent to eq.
     2.26), so the slope and the correlation are significant together.
6. **Significance:** p < 0.05 / k, where k is the number of files of the recording fitted for that
   measure, as in Analysis 1. The four sign classes are the same.

**Departures from the place-cell code:**
- No circular-shift shuffle, and therefore no parametric gate before it; significance comes from
  the parametric test.
- Bonferroni over the files of each recording.

### 3.2 Tables

`PC_bin/PC_bin_fits.xlsx` has one sheet per measure and one row per file, with these columns:
- r, r², p, slope, intercept;
- k, α, significant, class;
- number of in-range samples and of fitted speed bins;
- fitted speed range (smoothed speed, min–max);
- number of time bins and unbroken runs in the file.

### 3.3 Figures

PC_bin draws the same summary figures as Analysis 1, using the same code, in `PC_bin/`. There are
no per-file figures. The differences from Analysis 1 are:

- **Three measures:** frequency, power (dB) and power (µV²), so every multi-measure figure has a
  third panel or bar.
- **Points:** the *smoothed* samples. Coloured points are in the fit (1–90 cm/s); gray points are
  outside 1–90 cm/s. Dotted vertical lines mark 1 and 90 cm/s.
- **Lines:** each file's weighted fit line, drawn over its fitted smoothed-speed range (min–max
  of its in-range samples). Significant files have a black outline.
- **Titles:** carry "Place-cell binned method (PC_bin)".

| Figure | What it shows (as in Analysis 1, section 2.3) |
|---|---|
| `PC_bin_AllFiles.png` | Every file in one panel per measure |
| `PC_bin_AllFiles_ByAnimal.png` | The same, rows = measures, columns = animals |
| `FileSlopes_Frequency.png`, `FileSlopes_PowerAbsdB.png`, `FileSlopes_Power.png` (+ `.xlsx`) | Slope per file by animal; t-test, Wilcoxon and mixed model on the slopes |
| `IndividualCorrel_PercentPositive.png` | % of fitted files per class, all files and per animal |
| `IndividualCorrel_AllMeasuresSignificant.png` (+ `.xlsx`) | Files significant for **all three** measures, by sign combination: all positive, mixed signs or all negative. It replaces the two-measure "BothSignificant" figure. |
| `IndividualCorrel_AllFilesSignificant.png` (+ `.xlsx`) | Sessions whose fitted files are all significant, one bar per measure |
| `IndividualCorrel_per_file.xlsx` | Every file's fit and the class counts |

---

## 4. How the two analyses differ, and known limitations

| | Per-file regression (Analysis 1) | PC_bin (Analysis 2) |
|---|---|---|
| Points before binning | Raw 0.25 s time bins | Smoothed samples (σ 0.3 s) |
| Speed range | 4 cm/s to the file's 90th percentile of moving speed | 1–90 cm/s (immobile samples above 1 cm/s included) |
| Bin width, start | 5 cm/s from 4 cm/s | 4 cm/s from 1 cm/s |
| x per bin | Median speed of the bin | Bin centre |
| Sparse bins | Kept, down-weighted | Dropped below 0.2 % of samples, the rest down-weighted |
| Fit | WLS, weights = epochs per bin | WLS, weights = samples per bin |
| Reported statistic | β₁, R², p | Weighted Pearson r, slope, p |
| Measures | Frequency, power (dB) | Frequency, power (dB), power (µV²) |

Limitations to keep in mind (from checking against Chatterjee & Hadi, Chapters 2 and 7):

- **Few points per fit.** With 3 speed bins the test has 1 degree of freedom: it is valid only
  if the errors are normal, which can't be checked, and has little power. In Analysis 1, 84 of
  the 208 fitted files have 3 bins.
- **R² convention.** The R² (and PC_bin's r) are weighted. Chatterjee & Hadi report the
  unweighted R² of the WLS line, so the two are not directly comparable. A decision on which to
  report is pending.
- **β₀ is an extrapolation.** It is the predicted theta at 0 cm/s, outside the fitted range in
  Analysis 1. It is used only to draw the lines and should not be read as theta at rest.
- **Dependence between epochs.** Neighbouring 0.25 s epochs are correlated in time. Both analyses
  test bin medians, with n = number of bins, so this matters much less than in a fit on
  individual samples. It still makes each bin's effective count smaller than its epoch count.
- **Power in µV²** (PC_bin only) is skewed. The dB scale is the better-behaved measure for a
  linear fit.

## References

- Chatterjee, S. & Hadi, A. S. (2012). *Regression Analysis by Example*, 5th ed. Wiley.
  Chapter 2 (simple linear regression), Chapter 7 (weighted least squares).
- Dunn, S. L. S., Town, S. M., Bizley, J. K. & Bendor, D. (2022). Behaviourally modulated
  hippocampal theta oscillations in the ferret persist during both locomotion and immobility.
  *Nature Communications* 13, 5905. Code: https://github.com/slsdunn/theta-paper-code
