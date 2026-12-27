# ECCM · Exact Certificate–Cut Method

**An Exact Certificate–Cut Method for Linear Optimization over Integer Efficient Sets**  
*A Real-Data Portfolio Application Based on the Algiers Stock Exchange*

Ramdani Zoubir, Leila Younsi Abbaci, Brahmi Boualem and Iftissen El-Ghani

Submitted for publication in [*Pesquisa Operacional*](https://www.scielo.br/journal/pope/about/).

**[Explore the study](https://ramdani-sudo.github.io/An-Exact-Certificate--Cut-Method-for-Linear-Optimization-over-Integer-Efficient-Sets/)** · [Compare methods](https://ramdani-sudo.github.io/An-Exact-Certificate--Cut-Method-for-Linear-Optimization-over-Integer-Efficient-Sets/#results) · [Seven tables](https://ramdani-sudo.github.io/An-Exact-Certificate--Cut-Method-for-Linear-Optimization-over-Integer-Efficient-Sets/#tables) · [Six figures](https://ramdani-sudo.github.io/An-Exact-Certificate--Cut-Method-for-Linear-Optimization-over-Integer-Efficient-Sets/#figures) · [Algiers portfolio](https://ramdani-sudo.github.io/An-Exact-Certificate--Cut-Method-for-Linear-Optimization-over-Integer-Efficient-Sets/#portfolio) · [Reproduce the experiments](docs/reproduction.md)

## Research question

Which integer decision maximizes a linear preference among the efficient decisions of a multiobjective integer linear program? For example, an investor may want the largest historical dividend score among portfolios that are efficient for terminal wealth and liquidity.

ECCM solves a master problem and projects the candidate onto the efficient set. If a gap remains, it finds an integer move that improves at least one criterion without worsening the others. The same move proves the inefficiency of every feasible decision to which it applies. One cut excludes all these decisions.

[Problem, certificate and worked example](docs/methods.md) · [Results and interpretation](docs/results.md) · [Download the repository](https://github.com/Ramdani-sudo/An-Exact-Certificate--Cut-Method-for-Linear-Optimization-over-Integer-Efficient-Sets/archive/refs/heads/main.zip)

## Main findings

The four methods certified the same optimal preference on **all 1,260 random instances**. Times below are means in milliseconds. Counts are mean numbers of completed optimization subproblems per instance.

| Method | Packing time (ms) | Packing count | Binary time (ms) | Binary count | MATLAB code |
|:--|--:|--:|--:|--:|:--|
| **ECCM** | 67.14 | **8.35** | **139.4** | **4.3** | [Random](Programmes_MATLAB/Random/+calibre/eccm.m) · [Portfolio](Programmes_MATLAB/MATLAB/+calibre/eccm.m) |
| Jorge (2009) | **67.05** | 12.84 | 177.3 | 7.6 | [Random](Programmes_MATLAB/Random/+calibre/jorge.m) · [Portfolio](Programmes_MATLAB/MATLAB/+calibre/jorge.m) |
| Boland et al. (2017) | 94.16 | 18.83 | 213.2 | 8.6 | [Random](Programmes_MATLAB/Random/+calibre/boland.m) · [Portfolio](Programmes_MATLAB/MATLAB/+calibre/boland.m) |
| Zerfa and Chergui (2026), O2ES | 175.44 | 56.62 | 332.3 | 18.2 | [Random](Programmes_MATLAB/Random/+calibre/o2es.m) · [Portfolio](Programmes_MATLAB/MATLAB/+calibre/o2es.m) |

**Packing.** ECCM completed 34.9% fewer subproblems than Jorge. Their mean times were close. Jorge ran faster on 688 of the 1,080 instances and had the lower median time. All methods used a common exact search for packing masters and projections.

**Binary instances.** ECCM had the lowest mean time in five of six configurations. Its time advantage over Jorge was significant after Holm correction only for 16 variables, 12 constraints and eight criteria. These instances use local capacities and MATLAB’s `intlinprog`.

**Algiers Stock Exchange.** Two of the 87 efficient outcomes maximize the historical dividend score at **51,624.27 DA**. All four methods returned the same portfolio. ECCM certified optimality in 34 completed subproblems in each of its eight runs. The four 15-second Jorge runs found the optimum but ended before proof. These are repeated measurements on one problem.

## Files behind the results

| Experiment | Design | Files |
|:--|:--|:--|
| Integer packing | 36 configurations × 30 instances × 4 methods | [Models](Programmes_MATLAB/Random/plan30/instances.mat) · [4,320 runs](Programmes_MATLAB/S1_runs.csv) · [Audit](Programmes_MATLAB/S7_audit.csv) · [Summary](Programmes_MATLAB/S8_summary.csv) |
| Binary problems | 6 configurations × 30 instances × 4 methods | [Models](Programmes_MATLAB/Random/robustesse/instances.mat) · [720 runs](Programmes_MATLAB/S9_binary.csv) · [Summary](Programmes_MATLAB/S12_summary.csv) |
| ECCM control | 1 additional run per packing instance | [1,080 runs](Programmes_MATLAB/S6_control.csv) · [Summary](Programmes_MATLAB/S8_control.csv) · [Tests](Programmes_MATLAB/S5_ablation.csv) |
| Portfolio | 1 case × 2 limits × 4 starts × 4 methods | [Model](Programmes_MATLAB/MATLAB/alger_modele.json) · [32 runs](Programmes_MATLAB/S2_portfolio.csv) · [Efficient frontier](Programmes_MATLAB/reference_alger.json) |

The 5,040 random comparison runs exclude the paired control and all pilot timings. Match the methods by instance and SHA-256 fingerprint. Elapsed time in the raw files is in seconds. A shared optimal value can correspond to different decisions.

| Statistical evidence | Integer packing | Binary |
|:--|:--|:--|
| Four-method ranks | [Friedman](Programmes_MATLAB/S4_Friedman.csv) | [Friedman](Programmes_MATLAB/S11_Friedman.csv) |
| ECCM against each alternative | [Wilcoxon with Holm correction](Programmes_MATLAB/S3_Wilcoxon.csv) | [Wilcoxon with Holm correction](Programmes_MATLAB/S10_Wilcoxon.csv) |

[Pooled comparisons and bootstrap intervals](Programmes_MATLAB/S14_paired.csv) · [Subproblem count checks](Programmes_MATLAB/S13_calls.csv) · [Portfolio data sources](docs/results.md#algiers-stock-exchange)

## Quick start

Extract the complete repository. Keep an untouched copy because several audit scripts rebuild derived CSV files. For offline access, open [docs/index.html](docs/index.html) in a browser after extraction. The charts and downloads use embedded data.

### Check the data without MATLAB

From the repository root in a Python 3.10 or later environment, run

```sh
python -m pip install -r requirements.txt
cd Programmes_MATLAB
python export_instances.py
python audit_main.py
python verifier_portefeuille.py
python paired.py
python figures_manuscript.py
```

The [instance checker](Programmes_MATLAB/export_instances.py) verifies the fingerprints of 1,260 distinct models against the experimental plans and all 5,040 main records. Run `python export_instances.py --output ECCM_instances.zip` to create one JSON file per model and a CSV index.

The [manuscript plotting script](Programmes_MATLAB/figures_manuscript.py) writes six vector PDFs to `manuscript_figures/`. In manuscript order they are `fig1.pdf`, `fig2.pdf`, `fig3.pdf`, `stat.pdf`, `fig4.pdf` and `fig5.pdf`. The original PDFs at the repository root and the original plotting script remain part of the [checksummed archive](SHA256SUMS).

### Run MATLAB

The recorded experiments used MATLAB R2022b, Optimization Toolbox and two local workers from Parallel Computing Toolbox. Start in the repository root. To solve the first packing instance, run

```matlab
cd(fullfile('Programmes_MATLAB','Random'))
D = calibre.charger30(pwd);
r = calibre.methode(D.P{1},'ECCM',300);
assert(strcmp(r.status,'OPTIMAL') && r.value == 30 && r.ub == 30)
```

Use separate MATLAB sessions for the random and portfolio experiments. Each directory contains its own `+calibre` package. Avoid adding the entire repository recursively to the MATLAB path.

| Experiment | MATLAB driver | Expected rows |
|:--|:--|--:|
| Packing with control | [etude_complete.m](Programmes_MATLAB/Random/etude_complete.m) | 5,400 |
| Binary | [lancer_robustesse.m](Programmes_MATLAB/Random/lancer_robustesse.m) | 720 |
| Portfolio | [lancer_portefeuille.m](Programmes_MATLAB/MATLAB/lancer_portefeuille.m) | 32 |

The [reproduction guide](docs/reproduction.md) gives the commands for each experiment, independent checks, statistical tests and restart instructions. Compare final values, bounds, feasibility and efficiency before interpreting machine-dependent times.

[Detailed replication notes](Programmes_MATLAB/README.txt) · [Guide en français](Programmes_MATLAB/LIRE_MOI.txt)
