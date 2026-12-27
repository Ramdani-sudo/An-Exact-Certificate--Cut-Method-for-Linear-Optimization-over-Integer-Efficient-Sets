[Repository home](../README.md) · [Problem and methods](methods.md)

# Reproducing the ECCM experiments

To check the reported results and redraw the figures, start with the Python commands below. To measure running times on your own machine, use the MATLAB sections.

**Work on a copy of the complete repository.** Several checks replace derived CSV files, so retain an untouched copy of the archive. Preserve the original bytes of the [packing plan](../Programmes_MATLAB/Random/plan30/) and [portfolio model](../Programmes_MATLAB/MATLAB/alger_modele.json). MATLAB checks their SHA-256 hashes, so even a change in line endings can cause an error.

## 1. Check the archived results and redraw the figures

Start at the repository root in an isolated Python 3.10 or later environment. Keep assertions enabled. The checks depend on them.

```sh
python -m pip install -r requirements.txt
cd Programmes_MATLAB
python export_instances.py
python audit_main.py
python verifier_portefeuille.py
python paired.py
python figures_manuscript.py
```

| Script | What to check |
|---|---|
| [export_instances.py](../Programmes_MATLAB/export_instances.py) | Compares the two MATLAB instance files against the plans and all 5,040 reported runs. Add `--output ECCM_instances.zip` to export one JSON file per instance and an index of the original fingerprints. |
| [audit_main.py](../Programmes_MATLAB/audit_main.py) | Rebuilds S7 and both S8 tables from the packing observations, control, audit and configuration summaries. Each of the 1,080 instances has four main runs and one separate control. |
| [verifier_portefeuille.py](../Programmes_MATLAB/verifier_portefeuille.py) | Checks the 32 recorded portfolio decisions against the original constraints and reference frontier. Writes `S2_portfolio.csv`. |
| [paired.py](../Programmes_MATLAB/paired.py) | Reads S1 and S9, checks agreement on the optimal values and writes `S14_paired.csv`. The bootstrap resamples matched observations within each configuration 10,000 times. |
| [figures_manuscript.py](../Programmes_MATLAB/figures_manuscript.py) | Writes six vector PDFs to a new `manuscript_figures/` directory at the repository root. In manuscript order they are `fig1.pdf`, `fig2.pdf`, `fig3.pdf`, `stat.pdf`, `fig4.pdf` and `fig5.pdf`. |

The original [figures.py](../Programmes_MATLAB/figures.py) and the six PDFs at the root belong to the archived experiment. Use `figures_manuscript.py` for the manuscript layout and portfolio annotations. Run `sha256sum -c SHA256SUMS` from the repository root on an untouched download to check the 243 original files on systems with GNU coreutils.

The archived [packing](../Programmes_MATLAB/S1_runs.csv) and [binary](../Programmes_MATLAB/S9_binary.csv) tables contain 4,320 and 720 runs. Match the four methods by instance and fingerprint. Each row should have `proof = 1`, `gap = 0` and `value = verified_optimum = upper_bound`. Different optimal decision vectors can have the same preference. Use `elapsed_s` for wall time, `calls` for subproblems started and `completed` for those proved optimal or infeasible.

## 2. Verify the optima independently

Continue in `Programmes_MATLAB`. These checks require more computation.

```sh
python frontiere.py
cd Random
python controler_independant.py
python synthese.py
python diffuser.py
python verifier_robustesse.py
python analyse_robuste.py
python verification_appels.py
```

- [frontiere.py](../Programmes_MATLAB/frontiere.py) uses SciPy's integer solver to reconstruct the 87 efficient portfolio images and compare the best preference at each image with the independent reference.
- The packing checker enumerates feasible allocations and verifies the five returns per instance. The next two scripts check the statistics and separate the main runs from the ECCM control in `mesures30`.
- The binary checker enumerates the binary vectors for each problem. Its results and statistical summary are in `robustesse/verified.csv` and `robustesse/summary.csv`.
- The last command checks the call counts in S13 against the archived earlier runs. It applies only to the supplied measurements.

The Python checks use the stored Friedman permutation probabilities. To repeat the 19,999 permutations and recompute the paired Wilcoxon tests and Holm adjustments from the saved observations, set MATLAB's current folder to [Programmes_MATLAB/Random](../Programmes_MATLAB/Random/) and run the following commands on the working copy.

```matlab
[W,F,G] = statistiques_30('mesures30');
[Wb,Fb,Gb] = statistiques_robustesse('robustesse');
```

## 3. Run the random experiments in MATLAB

The study used MATLAB R2022b with Optimization Toolbox on Windows 11, an Intel Core i7-1065G7 and 16 GB of RAM. Packing uses a shared exact search. The binary and portfolio experiments use `intlinprog`. The random experiments used two local workers from Parallel Computing Toolbox. Use a fresh MATLAB session with no active pool or a pool of exactly two workers. For a serial run, change the first argument of each benchmark driver from `2` to `1`.

The folders `Random` and `MATLAB` each contain a different `+calibre` package. Use separate sessions and avoid adding the repository recursively to the MATLAB path.

With `Programmes_MATLAB/Random` as the current folder, first check the fixed plan and solve one packing instance. The first problem in the plan is `n135_m105_p8_r01`.

```matlab
D = calibre.charger30(pwd);
r = calibre.methode(D.P{1},'ECCM',300);
assert(strcmp(r.status,'OPTIMAL') && r.value == 30 && r.ub == 30)
```

Run one experiment at a time. Choose unused output names for new timings. Each method has a 300-second limit per instance.

```matlab
T = etude_complete(2,'packing_review');
assert(height(T) == 5400)
```

The [packing driver](../Programmes_MATLAB/Random/etude_complete.m) runs 36 configurations with 30 distinct instances each. It computes the statistics automatically. The 5,400 rows include 1,080 control runs excluded from the four-method comparison.

```matlab
U = lancer_robustesse(2,'binary_review');
assert(height(U) == 720)
[Wb,Fb,Gb] = statistiques_robustesse('binary_review');
```

The [binary driver](../Programmes_MATLAB/Random/lancer_robustesse.m) generates six configurations with 30 instances each. Both drivers write `resultats.csv` and `tout.mat` in the named folder under `Random`. The statistical routines require all runs to have an optimality proof. If a run times out, inspect it separately and retain its status and bound.

**Pausing and resuming.** Place an empty `PAUSE.txt` in the active output folder. The driver returns an empty result after the current block. Skip the row-count check until completion. Remove the marker and repeat the same driver command with unchanged code, plan, MATLAB version and worker count. The driver reuses completed blocks. Avoid calling `lancer_30` or `lancer_robustesse` without an output name, since their defaults point to the archived measurements.

To verify the new runs, execute these commands from `Programmes_MATLAB/Random` in the Python environment.

```sh
python controler_independant.py packing_review
python synthese.py packing_review
python diffuser.py packing_review
python verifier_robustesse.py binary_review
python analyse_robuste.py binary_review
```

Compare `packing_review/mesures_principales.csv` with S1, `packing_review/mesures_controle.csv` with S6 and `binary_review/verified.csv` with S9. The plotting and paired-analysis scripts in step 1 still read the archived supplement files.

## 4. Run the Algiers portfolio experiment

Open a separate MATLAB session in [Programmes_MATLAB/MATLAB](../Programmes_MATLAB/MATLAB/). Choose a new destination for each run. The [portfolio driver](../Programmes_MATLAB/MATLAB/lancer_portefeuille.m) rejects an existing folder.

```matlab
[T,R] = lancer_portefeuille('equilibre','portfolio_review');
assert(height(T) == 32)
```

The balanced schedule runs four methods in four orders at each of two limits, 15 and 300 seconds, on a single portfolio problem. The output folder contains `mesures.mat`, `mesures.csv` and `mesures.json`. The CSV reports dividends and bounds in DA. The JSON stores both in centimes.

Compare the results with [S2](../Programmes_MATLAB/S2_portfolio.csv). Two efficient images attain **51,624.27 DA**. In the archive, ECCM certified this value in all eight runs, completing 34 subproblems each time. Four 15-second Jorge runs attained the same value without a proof by the deadline. An optimal objective value and a timely certificate answer different questions. Timings and proof status can vary across machines.
