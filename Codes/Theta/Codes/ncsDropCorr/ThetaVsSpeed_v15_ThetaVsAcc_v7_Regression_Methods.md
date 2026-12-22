# Theta frequency and power vs. running speed, acceleration and deceleration: per-file regression

Analysis scripts: `ThetaVsSpeed_v15_Unsmoothed.py` (speed) and `ThetaVsAcc_v7_Unsmoothed.py`
(acceleration, deceleration).

Figures (all under `X:\NMR_group_data\Runita\Analysis\Thesis\Corr_Data_SpkQltyFilt\SpikeQualityFilt\SpikeQualityFilt_v1_PlaceCellData\PC_True_SiSkaggsAdptBin_Final\Results`):

| Predictor | Folder |
|---|---|
| Running speed | `ThetaVsSpeed\Mobility_v15_Unsmoothed` |
| Acceleration | `ThetaVsAcc_ACGTheta_v5_Unsmoothed\Acc` |
| Deceleration | `ThetaVsAcc_ACGTheta_v5_Unsmoothed\Decel` |

Each folder holds the same five figures, described in section 4:

| Figure | Content |
|---|---|
| `DunnFig3_AllFiles.png` | Every file's points and regression line, one panel per measure |
| `FileSlopes_Frequency.png` | Slope of each file, theta frequency, with group tests |
| `FileSlopes_PowerAbsdB.png` | Slope of each file, theta power (dB), with group tests |
| `IndividualCorrel_PercentPositive.png` | % of files per slope class |
| `IndividualCorrel_AllFilesSignificant.png` | % of sessions with every file significant |

---

## 1. Input data

- **Unit of analysis: the .ncs file**, one LFP channel of one recording. Copies of the same
  signal are dropped, leaving 219 files from four animals (Fa8477, Fa1059, Fa23BD, Fa5834).
- **Session (recording):** the folder whose files were recorded together. There are 81 sessions,
  with 1 (5 sessions), 2 (14) or 3 (62) files each. The session is used for the Bonferroni
  correction and as the grouping factor of the mixed model.
- **Epochs:** each file is divided into 0.25 s time bins ("epochs"). Each epoch has:
  - **Frequency:** the median instantaneous theta frequency (Hz) from the peak–trough method of
    Dunn et al. (2022).
  - **Power:** 10·log10 of the median instantaneous theta power, in dB re 1 µV².
  - **Speed:** running speed (cm/s) from the cleaned tracking position.
  - **Acceleration:** a = (v₊₁ − v₋₁) / (2 × 0.25 s) (cm/s²), the central difference of the
    speeds of the neighbouring epochs. It is computed on the full, gap-free grid of epochs before
    any epoch is removed, so the neighbours are always the adjacent 0.25 s epochs.
    Speeding up gives a > 0; slowing down gives a < 0.
- **Epochs kept:** only epochs inside ACG-defined theta epochs. Epochs touching ADC saturation
  are removed.
- **No smoothing:** speed, acceleration, frequency and power are the unsmoothed epoch values.

---

## 2. Per-file regression (Dunn et al. 2022, Fig. 3 method, weighted least squares)

The same steps are run for each file and each measure (theta frequency, theta power in dB), with
running speed, acceleration or deceleration as the predictor x.

### 2.1 Epochs in the fit

- **Speed:** epochs with speed ≥ 4 cm/s ("moving"). All moving speeds are used: there is no
  upper speed cut. Epochs < 4 cm/s are immobile and are not fitted.
- **Acceleration:** moving epochs (speed ≥ 4 cm/s) with a ≥ 2 cm/s². x = a.
- **Deceleration:** moving epochs (speed ≥ 4 cm/s) with a < −2 cm/s². x = |a|, so a positive
  slope means theta rises with harder braking.
- Epochs with −2 ≤ a < 2 cm/s² (the near-zero bin) are in neither the acceleration nor the
  deceleration analysis. There is no acceleration cut otherwise.

### 2.2 Steps

1. **Predictor bins:**
   - Speed: 4 cm/s bins starting at the mobility cut: [4, 8), [8, 12), … cm/s.
   - Acceleration and deceleration: 4 cm/s² bins centred on multiples of 4: [2, 6), [6, 10), …
     cm/s² of |a|.
2. **One point per bin:**
   - y = median of the measure over the bin's epochs;
   - x = median predictor value of the bin's epochs;
   - n = number of epochs in the bin.
3. **Sparse bins dropped.** A bin holding < 0.2 % of the file's epochs in the fit is left out.
4. **Fitted or not.** The file is fitted if ≥ 3 bins remain, with at least two different x
   values. Otherwise it is "Not fitted" and is left out of all counts and percentages. All 219
   files were fitted in every analysis.
5. **Weighted least-squares (WLS) line** through the kept bin points, weight wᵢ = nᵢ:
   - x̄_w = Σwᵢxᵢ / Σwᵢ and ȳ_w = Σwᵢyᵢ / Σwᵢ (weighted means)
   - β₁ = Σwᵢ(yᵢ − ȳ_w)(xᵢ − x̄_w) / Σwᵢ(xᵢ − x̄_w)²
   - β₀ = ȳ_w − β₁·x̄_w

   With all weights equal to 1 these are the ordinary least-squares formulas (Chatterjee & Hadi,
   eq. 2.14–2.15). The weights follow Chatterjee & Hadi §7.2.2: a bin's median is based on nᵢ
   epochs, so its variance is proportional to 1/nᵢ and its weight to nᵢ. A bin with few epochs
   therefore pulls the line less than a full one. The formulas reproduce the book's worked
   examples (Table 2.9, OLS; Tables 7.4–7.7, WLS).
6. **Slope test.**
   - Residual variance: σ̂² = Σwᵢeᵢ² / (n − 2), where eᵢ = yᵢ − β₀ − β₁xᵢ and n = the number of
     kept bins.
   - Standard error: s.e.(β₁) = σ̂ / √(Σwᵢ(xᵢ − x̄_w)²).
   - t = β₁ / s.e.(β₁), two-sided p from Student's t with n − 2 degrees of freedom.
7. **Significance.** A file is significant if p < 0.05 / k, where k is the number of files of its
   session fitted for that measure. This is a Bonferroni correction, as Dunn et al.'s 0.05 / 32
   channels.
8. **Class of each fitted file**, by the sign of β₁ and its significance:

   | Class | Colour |
   |---|---|
   | Positive, significant | dark red |
   | Positive, n.s. | light red |
   | Negative, n.s. | light blue |
   | Negative, significant | dark blue |

### 2.3 Departures from Dunn et al. (2022)

- Weighted, not ordinary, least squares.
- Moving = ≥ 4 cm/s (they used > 10 cm/s); no upper speed cut (they left out speeds above each
  session's 90th percentile). Instead, sparse bins (< 0.2 % of the epochs) are dropped.
- 4 cm/s bins (they used 5 cm/s).
- ACG theta epochs only (they used every epoch).
- Acceleration and deceleration as predictors are not in Dunn et al.; they use the same method
  with |a| in place of speed.

---

## 3. Group tests on the file slopes

These tests are shown in the `FileSlopes_*` figures. They are not part of Dunn et al., who give
mean ± SD only. They use the β₁ of every fitted file:

- mean β₁ ± SEM;
- one-sample t-test and Wilcoxon signed-rank test against 0, treating files as independent;
- linear mixed model β₁ ~ 1 + (1 | session), fitted by REML. Its intercept is the mean slope,
  allowing for files of the same session being similar. The slopes are rescaled to unit SD for
  the fit and the estimate is scaled back. If the session variance is estimated at 0, the model
  is the same as treating files as independent; the figure then says so.

---

## 4. Figures

Speed figures plot speed (cm/s) on the x-axis. Acceleration and deceleration figures plot
acceleration or |deceleration| (cm/s²), and their slopes are per cm/s². Each acceleration and
deceleration figure ends with a note stating which epochs it uses (a ≥ 2 or a < −2 cm/s²).

### 4.1 Every file together: `DunnFig3_AllFiles.png`

One panel per measure (theta frequency, theta power in dB), with all 219 files.

- **Points:**
  - every epoch in a fit, in the light (pastel) colour of its file's animal. They are drawn in
    random order so that no animal hides another;
  - immobile epochs (speed < 4 cm/s) in gray. They are not in the fits. In the acceleration and
    deceleration figures these are the immobile epochs with a ≥ 2 or a < −2 cm/s².
- **Lines:** one per file, its WLS line drawn from the lowest to the highest kept bin's median x,
  in the saturated colour of its animal.
  - Thin lines: files that are not significant.
  - Thicker lines with a black outline, drawn on top: significant files (p < 0.05 / k).
- **Panel title:** number of fitted files, files not fitted, and significant files.
- **Axes:**
  - y: 0.5th–99.5th percentile of all points, widened to include every line.
  - x, speed: 0 to the 99.9th percentile of moving speed. A dotted vertical line marks the
    4 cm/s mobility cut.
  - x, acceleration and deceleration: 0.1th–99.9th percentile of |a| of the epochs in the fits.
  - Both x ranges are widened to include every line.
- **Text below:** for each measure, the mean ± SD of β₁ and the number of significant files
  (+ / −), for all files and for each animal. The method follows, then the number of epochs
  outside the axes.

### 4.2 Slope of each file: `FileSlopes_Frequency.png`, `FileSlopes_PowerAbsdB.png`

One dot per fitted file: its β₁, grouped and coloured by animal, with horizontal jitter.

- **Dots:** significant files (p < 0.05 / k) have a black outline.
- **Black bar:** each animal's mean β₁.
- **Dashed line:** β₁ = 0.
- **Text below:**
  - the tests of section 3;
  - the number of files with a positive slope;
  - the numbers of significantly positive and significantly negative files;
  - the numbers of fitted files, sessions and animals.

### 4.3 Percent of files per class: `IndividualCorrel_PercentPositive.png`

Stacked 100 % bars of the four classes of section 2.2, step 8. The unit is the file: each file
is counted on its own, with the sign of its own slope.

- **Left panel ("All files"):** one bar per measure.
- **Middle and right panels:** one bar per animal, for theta frequency and for theta power (dB).
- **Denominator:** fitted files only; files not fitted are left out. "n =" above each bar is the
  number of fitted files.
- **Labels:** each segment shows its % and, where there is room, its count. Segments too thin for
  text have their % beside the bar.
- **Text below:** for each measure, the % of files with a positive slope, the % significantly
  positive, the % significantly negative, and the number of files not fitted.

### 4.4 Sessions with all files significant: `IndividualCorrel_AllFilesSignificant.png`

- **Unit:** the session.
- **Rule:** for each measure, a session counts if **every one of its fitted files** is
  significant. Files not fitted are left out of that count.
- **Bars:** one 100 % bar per measure; the denominator is all 81 sessions.
  - The coloured part is the sessions with all files significant, split by sign: all positive
    (red), all negative (blue) or mixed signs (purple).
  - Within each sign, the colour gets darker with the session's number of fitted files: 1, 2 or
    3 (see the legend).
  - The light gray remainder is the sessions where not all files are significant.
  - The numbers in the bars are session counts.
- **Broken y-axis:** the all-significant share is small, so the y-axis is broken (marked `~`)
  between that share + 2 % and 100 %, and the thin coloured part can be read.
- **Text below:** for each measure:
  - the number and % of sessions with all files significant, by sign;
  - for each number of fitted files per session (1, 2, 3), how many such sessions have all
    files significant.

---

## References

- Chatterjee, S. & Hadi, A. S. (2012). *Regression Analysis by Example*, 5th ed. Wiley.
  Chapter 2 (simple linear regression), Chapter 7 (weighted least squares).
- Dunn, S. L. S., Town, S. M., Bizley, J. K. & Bendor, D. (2022). Behaviourally modulated
  hippocampal theta oscillations in the ferret persist during both locomotion and immobility.
  *Nature Communications* 13, 5905. Code: https://github.com/slsdunn/theta-paper-code
