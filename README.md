# ECCM · Exact Certificate–Cut Method

**An Exact Certificate–Cut Method for Linear Optimization over Integer Efficient Sets**  
*A Real-Data Portfolio Application Based on the Algiers Stock Exchange*

Ramdani Zoubir, Leila Younsi Abbaci, Brahmi Boualem and Iftissen El-Ghani

This repository contains the MATLAB implementations of **ECCM**, **Jorge**, **Boland** and **O2ES** (Zerfa and Chergui), the fixed instances, the recorded solutions and timings, and the scripts for checking the results and drawing the figures.

[Detailed replication notes](Programmes_MATLAB/README.txt) · [Guide en français](Programmes_MATLAB/LIRE_MOI.txt) · [File checksums](SHA256SUMS)

## Inspect the archived results

The CSV files can be read without MATLAB. Download the complete repository using **Code → Download ZIP** and extract it before running any scripts.

| Experiment | Design | Observations | Files |
|---|---|---:|---|
| Main comparison | 36 configurations × 30 distinct instances × 4 methods | 4,320 | [Runs](Programmes_MATLAB/S1_runs.csv) · [Summary](Programmes_MATLAB/S8_summary.csv) · [Audit](Programmes_MATLAB/S7_audit.csv) |
| Paired ECCM control | One additional run on each of the same 1,080 instances | 1,080 | [Runs](Programmes_MATLAB/S6_control.csv) · [Summary](Programmes_MATLAB/S8_control.csv) · [Tests](Programmes_MATLAB/S5_ablation.csv) |
| Binary robustness study | 6 configurations × 30 distinct instances × 4 methods | 720 | [Runs](Programmes_MATLAB/S9_binary.csv) · [Summary](Programmes_MATLAB/S12_summary.csv) |
| Algiers portfolio | One case × 2 time budgets × 4 starts × 4 methods | 32 | [Runs and bounds](Programmes_MATLAB/S2_portfolio.csv) · [Frontier](Programmes_MATLAB/reference_alger.json) |

The main sample has 3, 5 or 8 objectives. The four methods attained the same optimal preference on each instance. On 144 instances they returned different optimal decisions. The fifth record per instance in the raw main checkpoints is the ECCM control. It is excluded from the four-method comparison. Pilot timings and earlier implementations are retained for audit only. Portfolio timings are reported separately.

### Statistical results

- Main comparison by configuration — [paired Wilcoxon tests with Holm adjustment](Programmes_MATLAB/S3_Wilcoxon.csv) and [Friedman tests](Programmes_MATLAB/S4_Friedman.csv).
- Binary comparison by configuration — [Wilcoxon](Programmes_MATLAB/S10_Wilcoxon.csv) and [Friedman](Programmes_MATLAB/S11_Friedman.csv).
- [Pooled paired comparisons and bootstrap intervals](Programmes_MATLAB/S14_paired.csv) and [subproblem count checks](Programmes_MATLAB/S13_calls.csv).

Elapsed time in the run files is in seconds. The study counts completed subproblems separately from solver calls. See the [replication notes](Programmes_MATLAB/README.txt) for the test families, random seeds, solver settings and interpretation of the control.

## Reproduce the experiments in MATLAB

The recorded experiments used MATLAB R2022b with Optimization Toolbox and two local workers from Parallel Computing Toolbox. Run one experiment at a time. **Do not add the whole repository to the MATLAB path.** The random and portfolio studies each have a different `+calibre` package. Start each code block in a fresh MATLAB session at the repository root.

### Main study

```matlab
cd(fullfile('Programmes_MATLAB','Random'))
D = calibre.charger30(pwd);       % Check the fixed plan without timing any runs
T = etude_complete(2);            % Four methods and the separate ECCM control
```

The [main driver](Programmes_MATLAB/Random/etude_complete.m) writes to a new timestamped directory. To inspect the original data, see the [fixed plan](Programmes_MATLAB/Random/plan30) and [checkpoints](Programmes_MATLAB/Random/mesures30).

### Binary robustness study

```matlab
cd(fullfile('Programmes_MATLAB','Random'))
folder = ['essai_binary_' datestr(now,'yyyymmdd_HHMMSS')];
U = lancer_robustesse(2,folder);
[W,F,G] = statistiques_robustesse(folder);
```

### Portfolio

```matlab
cd(fullfile('Programmes_MATLAB','MATLAB'))
[T,R] = lancer_portefeuille('equilibre');
```

The [portfolio driver](Programmes_MATLAB/MATLAB/lancer_portefeuille.m) measures the four methods with 15 s and 300 s limits. Runtimes depend on the machine. An attained value and a proof of optimality are separate outcomes.

## Check the archive and rebuild figures

Use a working copy because the audit rewrites the derived S7 and S8 tables and the plotting script writes PDFs to the repository root. With Python 3.10 or later and assertions enabled, run the following from the root.

```sh
cd Programmes_MATLAB
python audit_main.py
```

The audit uses the Python standard library and the archived measurements. To regenerate the figures using the supplied tables, run the following from the repository root in a separate terminal.

```sh
python -m pip install -r requirements.txt
cd Programmes_MATLAB
python figures.py
```

The [replication notes](Programmes_MATLAB/README.txt) also describe independent enumeration, the statistical scripts and how to validate a new run.

| Random instances | Portfolio |
|---|---|
| [Elapsed time](fig1.pdf) · [Completed subproblems](fig2.pdf) · [Paired observations](fig3.pdf) · [Statistical comparisons](stat.pdf) | [Efficient frontier](fig4.pdf) · [Holdings](fig5.pdf) |
