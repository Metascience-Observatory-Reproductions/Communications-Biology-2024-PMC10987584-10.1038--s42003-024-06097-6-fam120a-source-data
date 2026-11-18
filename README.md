# Reproducing data in "FAM120A deficiency improves resistance to cisplatin in gastric cancer by promoting ferroptosis" with a random number generator

**Summary**

- **756 of 827 cells** in 16 columns of the paper's Supplementary Data 1 workbook (sheets Figure 1, 2, 4, 6 and S1&S2: qRT-PCR relative expression of FAM120A, SLC7A11, YTHDC1, METTL3, METTL14 and WTAP, and IHC scores, in patient tissues) are reproduced exactly by R's default generator, `set.seed(75); rnorm()`.
- Recipe: each column is a block of consecutive normal draws, standardised to a round mean and SD (for example mean 1.0 and SD 0.41), with negative values replaced by their absolute value and rounded to the printed decimals. All 16 blocks lie in one stretch of the stream, positions 10252 to 11760.
- The paper presents these values as measurements ("measured by qRT‒PCR", "source data underlying the graphs"). It never says they were simulated.
- Supporting observations: the means and SDs are round numbers in 15 of 16 columns, and the Figure 6e "SLC7A11" columns are identical, cell for cell, to the Figure 2a "FAM120A" columns (61 of 61).
- 71 cells of the same columns do not reproduce; 24 of them equal the generated value shifted by a whole number.

## Paper

Niu L., Li Y., Huang G., Huang W., Fu J., Feng L. "FAM120A deficiency improves resistance to cisplatin in gastric cancer by promoting ferroptosis." *Communications Biology* 2024; 7: 399.
[doi:10.1038/s42003-024-06097-6](https://doi.org/10.1038/s42003-024-06097-6) ·
[Europe PMC](https://europepmc.org/article/PMC/PMC10987584).

## Dataset

The workbook `42003_2024_6097_MOESM3_ESM.xlsx` is "Supplementary Data 1". It has ten sheets with headers such as "Figure 1d: FAM120A mRNA level". Five (Figure 1, 2, 4, 6 and S1&S2) are transcribed cell by cell in `PMC10987584-fam120a-source-data.csv` (2,455 cells).

The reproduced columns are patient-tissue values: relative mRNA levels (Fig. 1d, 2a, 4d, 6b, S2g-i) and IHC scores (Fig. 1c). The Methods say: "A total of 87 GC tissues and their matched normal tissues were collected from patients who did not receive radiotherapy or chemotherapy enrolled in the Sichuan Provincial People’s Hospital between 2009 and 2017." Fig. 1 legend: "d FAM120A levels in in-house GC and adjacent normal tissues were measured by qRT‒PCR." Methods, RT-qPCR: "relative gene expression was calculated using the 2 −ΔΔCt method." Fig. 2 legend: "a FAM120A expression in cisplatin-sensitive and cisplatin-resistant tumors in the in-house cohort." Data availability: "The source data underlying the graphs in the paper can be found in Supplementary Data 1." The paper uses "randomly" only for allocating mice to groups, and reports no number for these columns that could be recomputed.

## Finding

```r
set.seed(75)
z <- rnorm(11800)                          # z[k + 1] is stream position k
blk <- function(pos, n, m, s, rows)        # n draws standardised to mean m, SD s; first `rows` used
  abs(m + s * as.vector(scale(z[(pos + 1):(pos + n)])))[1:rows]
round(blk(11004, 87, 1.0, 0.8, 87), 2)     # Figure 1d, Adjacent normal (E4:E90)
round(blk(11091, 87, 2.3, 1.7, 87), 2)     # Figure 1d, Tumor (F4:F90)
round(blk(10252, 39, 1.0, 0.41, 39), 2)    # Figure 4d YTHDC1, Sensitive (B4:B42)
round(blk(10447, 39, 1.64, 0.56, 22), 2)   # Figure S2g METTL3, Resistant (I4:I25)
```

- **Distributions.** Before rounding, each block has an exact round mean and SD (table below): for example the "Sensitive" columns have mean 1.0 and SDs 0.41, 0.31, 0.42 and 0.52, and the IHC scores are integers.
- **Resistant columns.** They hold the first 22 values of a 39-draw block; the other 17 draws are unused (S2g: Sensitive 10408-10446, Resistant 10447-10468, unused 10469-10485).
- **Negative values.** A negative result is published as its absolute value in all columns except Fig. S2i, Sensitive, whose one negative draw is kept (N15 = -0.09).
- The paper does not say the values were simulated.

`python replay.py` (NumPy only) writes `compare.csv`, and `Rscript replay.R` uses base R. They print:

    756 of 756 claimed cells reproduced
    756 of 756 claimed cells reproduced in R

| recipe id | cells | draws (first row) | mean | SD | reproduced |
|---|---|---|---|---|---|
| F1E, F1F (Fig. 1d, mRNA) | E4:E90, F4:F90 | 11004, 11091 | 1.0, 2.3 | 0.8, 1.7 | 78, 85 of 87 |
| F1B, F1C (Fig. 1c, IHC) | B4:B90, C4:C90 | 10656, 10743 | 50, 123 | 39, 102 | 69, 70 of 87 |
| F6B, F6C (Fig. 6b, mRNA) | B4:B90, C4:C90 | 11352, 11439 | 1.0, 2.6 | 0.7, 2.4 | 85, 87 of 87 |
| F2B, F2C (Fig. 2a) | B4:B42, C4:C25 | 11700, 11739 | 1.8, 3.2 | 1.9, 2.8 | 39 of 39, 13 of 22 |
| F4B, F4C (Fig. 4d) | B4:B42, C4:C25 | 10252, 10292 | 1.0, 1.565 | 0.41, 0.68 | 39 of 39, 13 of 22 |
| SH, SI (Fig. S2g) | H4:H42, I4:I25 | 10408, 10447 | 1.0, 1.64 | 0.31, 0.56 | 39 of 39, 22 of 22 |
| SK, SL (Fig. S2h) | K4:K42, L4:L25 | 10486, 10525 | 1.0, 1.4 | 0.42, 0.4 | 39 of 39, 17 of 22 |
| SN, SO (Fig. S2i) | N4:N42, O4:O25 | 10564, 10603 | 1.0, 0.86 | 0.52, 0.34 | 39 of 39, 22 of 22 |

The screen's five findings (19 blocks, 430 values) are sub-ranges of these columns.

### Published vs generated values (from `compare.csv`)

Generated values are rounded as printed; `compare.csv` has exact values for all 827 cells.

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Fig. 1d, Adjacent normal (E)</th><th colspan="2">Fig. 1d, Tumor (F)</th><th colspan="2">Fig. 6b, Adjacent normal (B)</th><th colspan="2">Fig. 6b, Tumor (C)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>1.12</td><td>1.12</td><td>4.57</td><td>4.57</td><td>0.79</td><td>0.79</td><td>0.24</td><td>0.24</td></tr>
<tr><td>5</td><td>1.72</td><td>1.72</td><td>4.46</td><td>4.46</td><td>0.08</td><td>0.08</td><td>1.43</td><td>1.43</td></tr>
<tr><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td></tr>
<tr><td>7</td><td>0.15</td><td>0.15</td><td>2.54</td><td>2.54</td><td>0.73</td><td>0.73</td><td>1.55</td><td>1.55</td></tr>
<tr><td>8</td><td>0.58</td><td>0.58</td><td>3.01</td><td>3.01</td><td>0.54</td><td>0.54</td><td>3.44</td><td>3.44</td></tr>
<tr><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td></tr>
<tr><td>88</td><td>1.45</td><td>1.45</td><td>2.01</td><td>2.01</td><td>0.87</td><td>0.87</td><td>5.06</td><td>5.06</td></tr>
<tr><td>89</td><td>1.13</td><td>1.13</td><td>0.55</td><td>0.55</td><td>1.45</td><td>1.45</td><td>4.75</td><td>4.75</td></tr>
<tr><td>90</td><td>0.55</td><td>0.55</td><td>3.08</td><td>3.08</td><td>1.81</td><td>1.81</td><td>1.19</td><td>1.19</td></tr>
</table>

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Fig. 4d YTHDC1, Sensitive (B)</th><th colspan="2">Fig. S2g METTL3, Sensitive (H)</th><th colspan="2">Fig. S2h METTL14, Sensitive (K)</th><th colspan="2">Fig. S2i WTAP, Sensitive (N)</th><th colspan="2">Fig. 2a FAM120A, Sensitive (B)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>0.89</td><td>0.89</td><td>0.71</td><td>0.71</td><td>1.06</td><td>1.06</td><td>1.23</td><td>1.23</td><td>5.28</td><td>5.28</td></tr>
<tr><td>5</td><td>0.26</td><td>0.26</td><td>0.98</td><td>0.98</td><td>0.37</td><td>0.37</td><td>0.85</td><td>0.85</td><td>1.72</td><td>1.72</td></tr>
<tr><td>6</td><td>0.86</td><td>0.86</td><td>1.01</td><td>1.01</td><td>0.61</td><td>0.61</td><td>0.61</td><td>0.61</td><td>0.58</td><td>0.58</td></tr>
<tr><td>7</td><td>0.46</td><td>0.46</td><td>1.2</td><td>1.20</td><td>0.8</td><td>0.80</td><td>1.5</td><td>1.50</td><td>3.88</td><td>3.88</td></tr>
<tr><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td></tr>
<tr><td>40</td><td>0.93</td><td>0.93</td><td>1.16</td><td>1.16</td><td>0.45</td><td>0.45</td><td>1.61</td><td>1.61</td><td>0.75</td><td>0.75</td></tr>
<tr><td>41</td><td>0.53</td><td>0.53</td><td>0.94</td><td>0.94</td><td>1.3</td><td>1.30</td><td>0.25</td><td>0.25</td><td>0.83</td><td>0.83</td></tr>
<tr><td>42</td><td>1.1</td><td>1.10</td><td>1.5</td><td>1.50</td><td>1.27</td><td>1.27</td><td>1.19</td><td>1.19</td><td>2.85</td><td>2.85</td></tr>
</table>

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Fig. S2g METTL3, Resistant (I)</th><th colspan="2">Fig. S2i WTAP, Resistant (O)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>2.63</td><td>2.63</td><td>0.3</td><td>0.30</td></tr>
<tr><td>5</td><td>0.5</td><td>0.50</td><td>0.79</td><td>0.79</td></tr>
<tr><td>6</td><td>1.38</td><td>1.38</td><td>0.86</td><td>0.86</td></tr>
<tr><td>7</td><td>2.25</td><td>2.25</td><td>0.56</td><td>0.56</td></tr>
<tr><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td></tr>
<tr><td>23</td><td>1.48</td><td>1.48</td><td>1.32</td><td>1.32</td></tr>
<tr><td>24</td><td>1.36</td><td>1.36</td><td>0.58</td><td>0.58</td></tr>
<tr><td>25</td><td>1.27</td><td>1.27</td><td>0.95</td><td>0.95</td></tr>
</table>

<table>
<tr><th rowspan="2">sheet row</th><th colspan="2">Fig. 1c IHC, Adjacent normal (B)</th><th colspan="2">Fig. 1c IHC, Tumor (C)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>4</td><td>47</td><td>47</td><td>189</td><td>189</td></tr>
<tr><td>5</td><td>54</td><td>54</td><td>208</td><td>208</td></tr>
<tr><td>6</td><td>63</td><td>63</td><td>65</td><td>65</td></tr>
<tr><td>7</td><td>31</td><td>31</td><td>221</td><td>221</td></tr>
<tr><td>8</td><td>84</td><td>84</td><td>86</td><td>86</td></tr>
<tr><td>...</td><td>...</td><td>...</td><td>...</td><td>...</td></tr>
<tr><td>88</td><td>41</td><td>41</td><td>274</td><td>274</td></tr>
<tr><td>89</td><td>49</td><td>49</td><td>48</td><td>48</td></tr>
<tr><td>90</td><td>14</td><td>14</td><td>288</td><td>288</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Copied columns.** Fig. 6e is labelled "SLC7A11 mRNA level" but its Sensitive and Resistant columns (L4:L42, M4:M25) equal Fig. 2a "FAM120A mRNA level" (B4:B42, C4:C25): 39 of 39 and 22 of 22 cells. Fig. 6d's FAM120A column equals Fig. 1d Tumor (87 of 87), as expected for the same tumours.
2. **Two SLC7A11 columns disagree.** Fig. 6b Tumor (C4:C90) and Fig. 6d SLC7A11 (J4:J90) both describe SLC7A11 in the in-house tumours. They share 2 of 87 cells (r = -0.16). Fig. 6d SLC7A11 has no generator match of its own.
3. **Sign pattern.** In the 2-decimal mRNA columns, 39 of 46 negative draws are published as their absolute value; across all absolute-value columns, 43 of 69. A relative expression (2^-ΔΔCt) cannot be negative; the only negative number in the five transcribed sheets is Fig. S2i N15.
4. **Round parameters from a free fit.** A least-squares fit of each column's mean and SD to its reproduced cells, without using the rounded values, gives for example 2.3002 and 1.7001 (Fig. 1d Tumor), 2.6001 and 2.3997 (Fig. 6b Tumor), 1.0003 and 0.4104 (Fig. 4d Sensitive).
5. **Whole-number shifts.** 24 of the non-reproducing cells equal the generated value minus 1 (15 cells), minus 2 (4 cells) or plus 3 (Fig. 2a Resistant, 5 cells), to within 0.02. Examples: Fig. 1d E36, published 1.42, generated 2.417; Fig. 2a C6, published 4.33, generated 1.326.
6. **No other long column matches.** Survival days (Fig. 1e, 6c) and the High group (Fig. 1e) have a best Pearson correlation of 0.44, 0.42 and 0.52 with any 87- or 55-draw window of the first 40,000 seed-75 draws.

## Not explained

- **71 cells do not reproduce:** 24 shifted by whole numbers (observation 5: F4C 8, SL 4, F1E 5, F6B 2, F2C 5); 12 other 2-decimal cells (Fig. 4d C5; Fig. S2h L22; Fig. 1d E6, E12, E20, E81, F12, F20; Fig. 2a C8, C9, C15, C16); and 35 IHC scores (Fig. 1c B 18, C 17). Five of them (E6, E12, E81, F12, F20) sit at draws within 0.2 of zero.
- Why negative draws appear as absolute values, and why some cells differ by a whole number, is not known.
- Fig. 4d Resistant starts at 10292, not the expected 10291, and its mean 1.565 is not round (13 of 22 cells).
- IHC scores are integers, so each cell is weaker evidence.
- The other columns of these sheets (survival, High/Low, cell-line and time-course tables) and the other sheets are not reproduced. Stream gaps (174 draws between Fig. 1c and 1d, 1d and 6b, 6b and 2a; 94 before Fig. S2g) may belong to unmatched columns.

## Open checks

- Raw qPCR output, lab records or an earlier version of Supplementary Data 1 would show how the values were produced.
- The sheets Figure 3, 5, 7, S3 and S5 have columns of only 9 to 24 values, too short to test against a stream; other seeds and generators were not searched beyond the screen.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-10).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

## Technical notes

- R's `rnorm` uses inversion with two uniform words per normal, so position k uses words 2k and 2k+1 of the Mersenne Twister after R's seed scrambling. `replay.py` reimplements both and the quantile function (AS 241) with NumPy only. `scale()` uses the n-1 SD.
- Resistant columns are standardised over 39 draws, not 22: with 22 the fitted mean and SD are not round (S2g: 1.661 / 0.637), with 39 they are (1.64 / 0.56).

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 1], column 'Figure 1d: FAM120A mRNA level' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11091, 0.969, 0.697)` | 11067–11090 | 23 of 23 |
| F1B2 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 1], column 'Tumor' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11178, 2.4488, 1.7179)` | 11158–11177 | 20 of 20 |
| F1B3 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 1], column 'Tumor' | — (R's generator) | R: `set.seed(75)`, then `rnorm(10770, 127, 96.6)` | 10752–10769 | 17 of 17 |
| F1B4 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 1], column 'Tumor' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11157, 2.448, 1.717)` | 11142–11156 | 15 of 15 |
| F2B1 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 2], column 'Figure 2a: FAM120A mRNA level' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11720, 2.314, 1.935)` | 11705–11719 | 15 of 15 |
| F3B1 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 4], column 'Figure 4d: YTHDC1 mRNA level' | — (R's generator) | R: `set.seed(75)`, then `rnorm(10291, 0.9989, 0.403)` | 10252–10290 | 39 of 39 |
| F4B1 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Figure 6b: SLC7A11 mRNA levels' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11400, 0.972, 0.647)` | 11365–11399 | 34 of 34 |
| F4B2 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Figure 6d:correlation analysis' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11178, 2.4488, 1.7179)` | 11158–11177 | 20 of 20 |
| F4B3 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Tumor' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11500, 2.644, 2.114)` | 11481–11499 | 19 of 19 |
| F4B4 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Figure 6d:correlation analysis' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11157, 2.448, 1.717)` | 11142–11156 | 15 of 15 |
| F4B5 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Figure 6e:SLC7A11 mRNA level' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11720, 2.314, 1.935)` | 11705–11719 | 15 of 15 |
| F4B6 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Figure 6b: SLC7A11 mRNA levels' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11422, 0.971, 0.648)` | 11408–11421 | 14 of 14 |
| F4B7 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Tumor' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11467, 2.65, 2.11)` | 11454–11466 | 12 of 12 |
| F4B8 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure 6], column 'Tumor' | — (R's generator) | R: `set.seed(75)`, then `rnorm(11480, 2.6448, 2.1145)` | 11468–11479 | 11 of 11 |
| F5B1 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure S1&S2], column 'Figure S2g: METTL3 mRNA level' | — (R's generator) | R: `set.seed(75)`, then `rnorm(10447, 1.119, 0.308)` | 10408–10446 | 39 of 39 |
| F5B2 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure S1&S2], column 'Figure S2h: METTL14 mRNA level' | — (R's generator) | R: `set.seed(75)`, then `rnorm(10525, 0.999, 0.439)` | 10486–10524 | 39 of 39 |
| F5B3 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure S1&S2], column 'Figure S2i: WTAP mRNA level' | — (R's generator) | R: `set.seed(75)`, then `rnorm(10603, 1.0365, 0.438)` | 10564–10602 | 39 of 39 |
| F5B4 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure S1&S2], column 'Resistant' | — (R's generator) | R: `set.seed(75)`, then `rnorm(10469, 1.7503, 0.5604)` | 10447–10468 | 22 of 22 |
| F5B5 | 42003_2024_6097_MOESM3_ESM.xlsx [Figure S1&S2], column 'Resistant' | — (R's generator) | R: `set.seed(75)`, then `rnorm(10625, 0.9, 0.4)` | 10603–10624 | 22 of 22 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `PMC10987584-fam120a-source-data.csv` | the five transcribed sheets, one row per cell |
| `replay.py` | NumPy-only replay of the recipe; writes `compare.csv` |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks (observations above) |
| `compare.csv` | published, generated and difference for the 827 cells |
| `requirements.txt` | `numpy` |
| `sources/` | the downloaded workbook (not committed) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Acknowledgements). "This work was supported by the Project of Department of Science and Technology of Sichuan Province (2022JDKP0079)."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
