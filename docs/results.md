[Repository home](../README.md) · [Problem and methods](methods.md) · [Reproduction guide](reproduction.md)

# Results and tables

All four methods proved the same optimal preference on every random instance. ECCM completed the fewest subproblems on average in both families. The time comparison depends on the family. Jorge had the lowest median packing time, while ECCM had the lowest mean binary time.

[Integer packing](#table-1) · [Paired tests](#table-3) · [Binary instances](#table-4) · [Portfolio data](#table-5) · [Holdings](#table-6) · [Time limits](#table-7)

Each configuration contains 30 distinct instances. A row in a run file records one method on one instance. Elapsed time is in seconds in the raw data and in milliseconds in Tables 1, 2 and 4. Counts measure completed optimization subproblems. The 1,080 [paired control runs](../Programmes_MATLAB/S6_control.csv) measure the joint effect of additional feasible images and their aggregate bound. They are excluded from all four-method comparisons.

## Table 1

**Integer packing. Overall results.** Each method solved the same 1,080 instances. All four certified every optimum within 300 seconds. Their mean optimal preference was 30.52.

| Method | Proofs | Mean time (ms) | Median time (ms) | Mean count | Median count | Total count |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ECCM | 1,080/1,080 | 67.14 | 38.44 | 8.35 | 6 | 9,023 |
| Jorge | 1,080/1,080 | 67.05 | 30.32 | 12.84 | 10 | 13,869 |
| Boland | 1,080/1,080 | 94.16 | 45.59 | 18.83 | 14 | 20,339 |
| O2ES | 1,080/1,080 | 175.44 | 70.64 | 56.62 | 34 | 61,149 |

Counts refer to completed optimization subproblems. ECCM solved 34.9% fewer than Jorge. Their mean times were close, but Jorge had the lower median. The separate ECCM control runs are excluded.

[S1_runs.csv](../Programmes_MATLAB/S1_runs.csv) · [S7_audit.csv](../Programmes_MATLAB/S7_audit.csv) · [S8_summary.csv](../Programmes_MATLAB/S8_summary.csv)

## Table 2

**Integer packing by problem size.** Here n counts variables, m counts resource constraints and p counts criteria. Each mean optimum covers 30 instances. Mean time T and mean completed subproblem count S cover all 90 instances at each size.

| n | m | Mean optimum (p = 3) | Mean optimum (p = 5) | Mean optimum (p = 8) | ECCM T (ms) | ECCM S | Jorge T (ms) | Jorge S | Boland T (ms) | Boland S | O2ES T (ms) | O2ES S |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 25 | 10 | 40.00 | 50.33 | 51.13 | 292.5 | 7.8 | 307.9 | 10.9 | 341.7 | 15.9 | 859.3 | 53.0 |
| 30 | 15 | 32.77 | 39.37 | 43.37 | 94.9 | 7.7 | 102.7 | 10.9 | 123.1 | 15.9 | 316.4 | 60.2 |
| 40 | 20 | 26.67 | 34.10 | 36.43 | 30.3 | 7.7 | 33.2 | 12.2 | 46.0 | 17.4 | 80.3 | 49.5 |
| 50 | 30 | 28.50 | 34.53 | 37.37 | 46.3 | 8.0 | 43.2 | 12.0 | 62.6 | 17.3 | 152.9 | 64.0 |
| 60 | 40 | 27.23 | 36.03 | 37.00 | 68.3 | 8.6 | 74.8 | 13.4 | 125.5 | 20.1 | 223.5 | 60.6 |
| 70 | 50 | 22.30 | 27.40 | 29.27 | 18.3 | 6.3 | 14.9 | 9.6 | 22.5 | 13.1 | 32.4 | 33.6 |
| 80 | 60 | 19.47 | 28.13 | 29.00 | 26.6 | 7.5 | 22.6 | 12.3 | 37.0 | 17.4 | 41.2 | 41.4 |
| 90 | 70 | 20.90 | 27.40 | 29.47 | 30.7 | 8.5 | 30.2 | 13.9 | 46.0 | 20.9 | 49.3 | 47.7 |
| 105 | 80 | 21.23 | 27.27 | 29.27 | 35.1 | 9.9 | 29.2 | 15.0 | 51.8 | 21.9 | 64.8 | 61.9 |
| 120 | 90 | 21.03 | 27.97 | 29.23 | 39.8 | 9.2 | 37.1 | 13.5 | 61.5 | 20.6 | 78.6 | 65.9 |
| 135 | 105 | 19.00 | 27.10 | 29.60 | 56.5 | 9.2 | 46.9 | 14.8 | 96.4 | 22.4 | 83.1 | 57.5 |
| 150 | 120 | 21.57 | 27.77 | 29.60 | 66.2 | 9.8 | 61.9 | 15.6 | 115.7 | 23.1 | 123.3 | 84.1 |

ECCM had the lowest mean subproblem count at all 12 sizes. As n rose from 60 to 70, the common resource bound fell from four units to three. The smaller feasible sets help explain the drop in time for all four methods.

[S1_runs.csv](../Programmes_MATLAB/S1_runs.csv) · [S8_summary.csv](../Programmes_MATLAB/S8_summary.csv)

## How to read the statistical tests

We ranked the four methods on the same instances for each measure. The Friedman test checks for differences among these rankings using 19,999 permutations. We also used two-sided paired Wilcoxon signed-rank tests to compare ECCM with each alternative. Holm’s correction controls the familywise error rate at 5% separately for each test type and instance family. The pooled comparisons have their own adjustment. For the bootstrap intervals we resampled complete sets of four observations within each configuration 10,000 times.

[Friedman, packing](../Programmes_MATLAB/S4_Friedman.csv) · [Friedman, binary](../Programmes_MATLAB/S11_Friedman.csv) · [Binary pairwise tests](../Programmes_MATLAB/S10_Wilcoxon.csv) · [Pooled effects](../Programmes_MATLAB/S14_paired.csv)

## Table 3

**Paired Wilcoxon tests on integer packing.** Across 36 configurations, Lower and Higher count the cases in which ECCM had significantly lower or higher values after Holm correction at 5%. NS means no significant difference. The final three columns pool 1,080 paired observations.

| Measure | Comparator | Lower | NS | Higher | Median ratio [95% CI] | Rank-biserial r | Adjusted p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Time | Jorge | 0 | 28 | 8 | 1.10 [1.08, 1.12] | 0.358 | 4.7e-25 |
| Time | Boland | 9 | 27 | 0 | 0.90 [0.87, 0.92] | -0.367 | 4.7e-26 |
| Time | O2ES | 21 | 15 | 0 | 0.59 [0.56, 0.63] | -0.760 | 4.2e-122 |
| Count | Jorge | 23 | 13 | 0 | 0.80 [0.76, 0.83] | -0.918 | 3.0e-138 |
| Count | Boland | 24 | 12 | 0 | 0.57 [0.54, 0.58] | -0.992 | 2.8e-199 |
| Count | O2ES | 34 | 2 | 0 | 0.25 [0.23, 0.26] | -1.000 | 9.0e-241 |

Ratios compare ECCM with the named method. A ratio below 1 or a negative r favors ECCM. The pooled signed-rank tests use log time ratios or paired count differences. NS does not establish equivalence. ECCM completed fewer subproblems than Jorge in 23 significant comparisons, while all eight significant time differences favored Jorge.

[S3_Wilcoxon.csv](../Programmes_MATLAB/S3_Wilcoxon.csv) · [S14_paired.csv](../Programmes_MATLAB/S14_paired.csv)

## Table 4

**Binary instances with local capacities.** Each row gives the mean optimal preference, mean time T and mean completed subproblem count S for 30 instances. The last row summarizes all 180 instances. Here n, m and p count variables, constraints and criteria.

| n | m | p | Mean optimum | ECCM T (ms) | ECCM S | Jorge T (ms) | Jorge S | Boland T (ms) | Boland S | O2ES T (ms) | O2ES S |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 8 | 3 | 23.90 | 126.1 | 3.9 | 123.6 | 6.4 | 151.3 | 7.0 | 139.0 | 9.2 |
| 12 | 8 | 5 | 24.97 | 86.3 | 3.4 | 116.2 | 5.9 | 136.5 | 6.4 | 204.4 | 12.6 |
| 12 | 8 | 8 | 26.33 | 110.8 | 3.9 | 134.4 | 7.0 | 195.5 | 8.0 | 413.1 | 23.7 |
| 16 | 12 | 3 | 34.77 | 152.8 | 4.5 | 179.6 | 7.8 | 232.4 | 8.8 | 203.2 | 10.9 |
| 16 | 12 | 5 | 34.93 | 189.2 | 4.9 | 219.9 | 8.3 | 248.5 | 9.6 | 371.1 | 17.7 |
| 16 | 12 | 8 | 38.27 | 171.4 | 5.1 | 290.4 | 9.9 | 315.3 | 11.7 | 663.2 | 35.4 |
| All |  |  | 30.53 | 139.4 | 4.3 | 177.3 | 7.6 | 213.2 | 8.6 | 332.3 | 18.2 |

ECCM had the lowest mean time in five of six configurations. Its time advantage over Jorge was significant after Holm correction only for 16 variables, 12 constraints and eight criteria. All four methods certified every optimum.

[S9_binary.csv](../Programmes_MATLAB/S9_binary.csv) · [S10_Wilcoxon.csv](../Programmes_MATLAB/S10_Wilcoxon.csv) · [S12_summary.csv](../Programmes_MATLAB/S12_summary.csv)

## Algiers Stock Exchange

The model maximizes terminal wealth and minimizes the liquidity burden of trades. It uses the historical dividend score to select among efficient portfolios. The two dates describe a single case. Its repeated runs measure timing variability. Historical payments do not predict future dividends.

Market sources from COSOB include the [2025 second-half bulletin, Tables 3 and 4](https://cosob.dz/wp-content/uploads/2026/02/BS-S2-VF-12-02-2026.pdf) and the [2024 annual report, Sections 3.1 and 3.2](https://cosob.dz/wp-content/uploads/2025/10/Rapport-Annuel-sur-lactivite-du-marche-des-valeurs-mobilieres-2024.pdf).

## Table 5

**Algiers Stock Exchange. Model inputs.** For September and December 2025, M is traded value in thousands of Algerian dinars, p is the rounded price in DA per share, V is volume in shares, u is the trading limit in shares and q is the liquidity coefficient. Dividends are historical amounts per share for 2024.

| Security | Sep M (KDA) | Sep p (DA) | Sep V | Sep u | Sep q | Dec M (KDA) | Dec p (DA) | Dec V | Dec u | Dec q | Dividend (DA) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ALL | 851 | 446 | 1,907 | 19 | 5 | 42,363 | 318 | 133,033 | 1,330 | 1 | 35.00 |
| BIO | 15,458 | 2,446 | 6,320 | 63 | 2 | 4,457 | 2,501 | 1,782 | 17 | 6 | 160.00 |
| CPA | 59,532 | 2,226 | 26,742 | 267 | 1 | 1,077,075 | 2,300 | 468,335 | 4,683 | 1 | 125.00 |
| BDL | 504,563 | 1,412 | 357,433 | 3,574 | 1 | 811,351 | 1,402 | 578,693 | 5,786 | 1 | 77.77 |
| SAI | 4,709 | 393 | 11,974 | 119 | 1 | 168 | 420 | 400 | 4 | 25 | 21.00 |
| MST | 43 | 717 | 60 | 0 | 167 | 2,181 | 808 | 2,700 | 27 | 4 | 8.00 |

The case assumes a 1,000,000 DA budget. Cash, single-security and sector ceilings are 10%, 40% and 75% of the budget. Trading is limited to 1% of monthly volume. The inputs come from the COSOB bulletin for the second half of 2025, Tables 3 and 4, and the 2024 annual report. The BDL dividend follows Section 3.1 of that report.

[frontiere.py](../Programmes_MATLAB/frontiere.py) · [alger_modele.json](../Programmes_MATLAB/MATLAB/alger_modele.json)

## Table 6

**Optimal portfolio returned by the four methods.** Holdings, purchases and sales are in shares. Each score contribution equals the December holding multiplied by the historical dividend per share. The score measures the investor’s preference based on past payments.

| Security | Sep held | Sep bought | Dec held | Dec bought | Dec sold | Score (DA) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BIO | 63 | 63 | 63 | 0 | 0 | 10,080.00 |
| CPA | 179 | 179 | 173 | 0 | 6 | 21,625.00 |
| BDL | 241 | 241 | 251 | 10 | 0 | 19,520.27 |
| SAI | 19 | 19 | 19 | 0 | 0 | 399.00 |
| Total dividend score |  |  |  |  |  | 51,624.27 |

In December the investor sells six CPA shares and buys ten BDL shares. This portfolio has terminal wealth of 1,014,814 DA and liquidity burden 581. A second efficient portfolio has the same final holdings and score, with wealth of 1,014,636 DA and burden 577.

[S2_portfolio.csv](../Programmes_MATLAB/S2_portfolio.csv) · [reference_alger.json](../Programmes_MATLAB/reference_alger.json) · [frontiere.py](../Programmes_MATLAB/frontiere.py)

## Table 7

**Portfolio performance by time limit.** Each row summarizes four runs on one instance. Calls and Completed count subproblems started and finished per run. Times are in seconds. The gap is the final upper bound minus the attained score of 51,624.27 DA.

| Limit (s) | Method | Proofs | Median (s) | Range (s) | Calls | Completed | Gap (DA) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 15 | ECCM | 4/4 | 2.44 | 2.13–2.78 | 34 | 34 | 0.00 |
| 15 | Jorge | 0/4† | 15.02 | 15.00–15.02 | 220–241 | 219–240 | 231.00–476.00 |
| 15 | Boland | 4/4 | 4.58 | 4.34–4.63 | 340 | 340 | 0.00 |
| 15 | O2ES | 4/4 | 3.81 | 3.40–4.59 | 342 | 342 | 0.00 |
| 300 | ECCM | 4/4 | 1.73 | 1.69–2.41 | 34 | 34 | 0.00 |
| 300 | Jorge | 4/4 | 24.96 | 23.84–26.44 | 256 | 256 | 0.00 |
| 300 | Boland | 4/4 | 4.51 | 4.22–5.23 | 340 | 340 | 0.00 |
| 300 | O2ES | 4/4 | 3.65 | 3.31–4.01 | 342 | 342 | 0.00 |

A dagger (†) marks a time limit reached without proof. All 32 runs returned the same optimal portfolio. In the four interrupted Jorge runs, independent verification confirmed zero loss despite the positive gaps. ECCM certified the score in 34 completed subproblems per run and recorded the lowest median time at both limits.

[S2_portfolio.csv](../Programmes_MATLAB/S2_portfolio.csv) · [reference_alger.json](../Programmes_MATLAB/reference_alger.json)

## Figures in manuscript order

The [plotting script](../Programmes_MATLAB/figures_manuscript.py) reads the archived results and produces the files below. See the [reproduction guide](reproduction.md) for the commands.

**Figure 1. Packing time by problem size and number of criteria** (`fig1.pdf`). The common resource limit falls from four units to three at 70 variables, reducing the number of feasible decisions. Each point on the logarithmic time axis averages 90 instances. Each bar averages 360.

**Figure 2. Completed subproblems on the packing instances** (`fig2.pdf`). With eight criteria, all four methods solved exactly two subproblems on the same 194 of 360 instances. The remaining 166 instances account for the differences in the means.

**Figure 3. ECCM and Jorge on the same packing instances** (`fig3.pdf`). ECCM solved fewer subproblems on 640 of the 1,080 instances. Jorge ran faster on 397 of those 640. The number of subproblems alone does not account for their individual costs or the time spent managing cuts.

**Figure 4. Paired ratios for packing and binary instances** (`stat.pdf`). Ratios below one favor ECCM. The circles summarize 1,080 packing instances and the squares summarize 180 binary instances. The families differ in size, constraints, variable domains and solution procedures, so no single factor explains the change in relative time.

**Figure 5. Wealth and liquidity on the efficient frontier** (`fig4.pdf`). Both stars represent the same historical dividend score of 51,624.27 DA. Moving from burden 577 to 581 raises terminal wealth by 178 DA without changing the final holdings.

**Figure 6. September and December portfolio holdings** (`fig5.pdf`). The preliminary portfolio and the portfolio in Table 6 involve the same December trades. Relative to the preliminary portfolio, the optimal one gains 41.79 DA in historical dividends and reduces the liquidity burden from 652 to 581, while terminal wealth falls by 2,916 DA.
