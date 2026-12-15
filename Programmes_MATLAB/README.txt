Computational supplement
An Exact Certificate--Cut Method for Linear Optimization over Integer Efficient Sets
A Real-Data Portfolio Application Based on the Algiers Stock Exchange

Ramdani Zoubir, Leila Younsi Abbaci, Brahmi Boualem and Iftissen El-Ghani
Corresponding author    Zoubir Ramdani    z.ramdani@univ-bba.dz

Section 5    Random problems

The main experiment uses 36 configurations with 30 distinct instances
per configuration. S1_runs.csv contains 4,320 timed runs, one for each of
ECCM, Jorge, Boland and O2ES on each of the 1,080 problems. The control
is a separate run of ECCM on each problem. It is excluded from Tables
1 to 3, Figures 1 to 3 and all comparisons among the four methods.

Why the generator changed
Earlier timeouts motivated a benchmark for which every returned solution
could be checked independently. A positive common resource bounds every
variable and makes it possible to cap the number of candidate allocations
before enumeration. We chose the greatest K with binomial(n+K,K) at most
one million. At least 1,000 feasible decisions, an allocation of at least
three units and an unattainable ideal point are required before drawing the
preference. No timing or algorithm outcome enters the acceptance rule.
The actual feasible sets have 9,005 to 433,607 decisions. The first ten
draws per configuration came from development of the revised generator.
All four methods were timed again on every problem. On the 720 later
draws (replications 11 to 30), mean times were 63.40 ms for ECCM and
64.23 ms for Jorge. Jorge was faster in 452 cases. ECCM and Jorge solved
6,015 and 9,247 subproblems, respectively. This subset is part of the
1,080 instances and does not enter the statistical tests a second time.

How to read the evidence
The four S1 records for a problem share an identifier and a SHA-256
fingerprint. The position column includes the separate control in the
execution order. elapsed_s is total wall-clock time in seconds. search_s
covers internal optimization only. calls counts launches and completed
counts subproblems certified optimal or infeasible. value is the returned
preference. upper_bound is the final bound and gap is the difference.
verified_optimum comes from independent enumeration. preference_loss
measures the effect of requiring efficiency, the unrestricted preference
optimum minus the optimum on the efficient set. A method's objective loss
is verified_optimum minus value. All 4,320 bound gaps and objective losses
were zero.

S7_audit.csv contains one row per instance. The value_ECCM, value_Jorge,
value_Boland and value_O2ES columns can be compared directly with optimum.
main_runs, main_efficient_returns and main_timely_proofs count four runs
per row. control_value, control_timely_proof and control_efficient_return
refer to the one additional ECCM run. The columns distinct_main_decisions
and distinct_main_values count different integer vectors and preference
values among the four methods only. different_decisions_same_value is one
when at least two distinct vectors attain the same preference. The counts
below describe the four returned vectors, not all optimal decisions.

Objectives    Problems    Same vector    Different vectors    Same value
3                  360            339                   21           360
5                  360            299                   61           360
8                  360            298                   62           360
All              1,080            936                  144         1,080

Of the 144 instances with different vectors, 133 had two distinct vectors
and 11 had three. Each vector was verified for feasibility, efficiency
and optimal preference. An equal objective value need not identify a
unique optimizer. The control is excluded from these counts.

S8_summary.csv has 144 rows, one per method and configuration. The 36
control summaries are in S8_control.csv. In both files temps_moyen and
temps_median are in seconds. All control records use the label ablation.
The original MATLAB checkpoints and Random/mesures30/resultats.csv retain
five observations per instance, four principal and one control. The two
counts efficient_decisions and timely_proofs in Random/mesures30/audit.csv
therefore equal five. They count verified returns and proofs, including
the control. They do not count distinct solutions or competing methods.

Interpreting the change in performance
The generator and the common search procedure both changed from the
original experiment. The absence of timeouts cannot be attributed to
ECCM alone. The control changes only the extra feasible images and their
aggregate bound. Holding the problems and solver fixed, enabling both
reduced the number of completed solves from 12,483 to 9,023 (27.7%)
and raised mean elapsed time from 62.97 to 67.14 ms (6.6%). This comparison
estimates their joint contribution. The binary study changes the resource
structure and the solver together and covers 12 and 16 variables.

S3_Wilcoxon.csv contains 216 paired comparisons with a single Holm family.
S4_Friedman.csv gives 72 omnibus tests with a separate Holm adjustment.
S5_ablation.csv records 72 separately adjusted exploratory paired tests.
S6_control.csv contains the 1,080 runs of ECCM without the extra witnesses
and their aggregate bound. For signed ranks the sign is ECCM minus
comparator. Negative values favor ECCM. temps_s denotes elapsed seconds
and sous_problemes completed subproblems. p_Holm is an adjusted probability.
Ties receive average ranks.

From the root of this supplement, run the following command with Python
3.10 or later and assertions enabled to rebuild S7, S8_summary and
S8_control from the archived measurements and enumeration checks.

    python audit_main.py

It uses only the standard library and does not rerun any optimizations.
To reproduce the enumeration itself, see the Random commands below.

S14_paired.csv records the supplementary pooled comparisons within each
sample. Run python paired.py here before python figures.py. Use Python
3.10 or later, NumPy and SciPy. Each contrast has ECCM first. Signed
ranks use log time ratios or count differences. A negative effect or
a median ratio below one favors ECCM. The conditional two-sided p-value
is twice the smaller inclusive tail, capped at one. A recurrence for
the signed-rank distribution uses the integer doubled midranks of all
nonzero observations and equiprobable signs, retaining ties. Holm
adjustment covers all six pooled comparisons within each sample.
The asymptotic column is a diagnostic and is not used to compute p_Holm.
The conditional calculation assumes independent signs under the null of
symmetry about zero. A group of heterogeneous configurations may mask
variation, so configuration-level tests remain the primary analysis.
Each 95% interval uses the 2.5 and 97.5 percentiles of 10,000 bootstrap
samples drawn by resampling the 30 matched quadruplets with replacement
in each configuration. The bootstrap replicates retain every configuration
at its original weight. The intervals are marginal. Mean time differences
are given in milliseconds. Ratios are computed within instances before
taking their median. With no discordant successes in either random sample,
a paired test of success rates is uninformative.

Use a fresh MATLAB session in Random. Do not add subfolders to the path.
The recorded runs used MATLAB R2022b with Optimization Toolbox and two
local workers from Parallel Computing Toolbox. Run the commands below
individually. The first two do not repeat the full timed experiment.

    D = calibre.charger30(pwd);
    [W,F,G] = statistiques_30('mesures30');
    V = tester_generalisation(50);
    T = etude_complete(2);

The last command creates a new output directory. Keep the +calibre folder
intact. plan30 contains the 1,080 fixed problems. donnees and the 1,440-row
file Random/pilot_360.csv are an earlier 360-problem pilot used solely to
verify overlap and compare implementations. They are distinct from the
4,320-row S1_runs.csv at the root of this supplement. No pilot time enters
an estimate in the paper. Random/mesures30 holds all five observations
per instance and the MATLAB checkpoints. Generation, timing and checking
are separate operations. Regeneration is optional and should only be
performed in a separate copy without plan30 using preparer_30.

From Random run these commands with Python 3.10 or later, NumPy, Numba
and SciPy, keeping assertions enabled. They validate the supplied runs.
A new measurement directory may be given as the argument to each script.
    python controler_independant.py
    python synthese.py
    python diffuser.py

Section 5    Additional checks

S9_binary.csv reports all 720 runs on 180 distinct binary problems with
local capacities. The fields use the same units as in S1_runs.csv.
loss is verified_optimum minus value. S10_Wilcoxon.csv and S11_Friedman.csv
give 36 paired and 12 omnibus tests, adjusted in two separate families.
S12_summary.csv gives the six configurations by method. These observations
are kept separate from the main study. From Random, use MATLAB as follows.

    [W,F,G] = statistiques_robustesse('robustesse');
    U = lancer_robustesse(2,'new_binary');
    [W,F,G] = statistiques_robustesse('new_binary');

Only the second command starts new timed runs. Run one study at a time.
With Python, verify the archived outcomes or supply a new result folder.

    python verifier_robustesse.py
    python analyse_robuste.py

S13_calls.csv matches runs to Random/before_correction.csv to check
the effects of the corrections to Jorge and Boland. Its 5,400 rows
include 4,320 principal and 1,080 control observations. The method
field identifies each row. ECCM, O2ES and control counts are unchanged. A lexicographic projection
on the packing problems already finds the best preference at its image.
Reusing it saved 5,927 and 6,945 calls, respectively. Earlier times are
excluded. To check the paired observations in Random, run

    python verification_appels.py

Section 6    One two-objective portfolio

S2_portfolio.csv contains four starts of each method at each of two
budgets. We retained the separate portfolio measurements. The efficiency
tests for Jorge and Boland there maximize the criterion sum alone, so the
packing optimization above does not apply. The 32 timings are excluded from the random-instance tests.
The six positions in a holding vector are ALL, BIO, CPA, BDL, SAI, MST.
Cash and dividends are in DA in the CSV. In mesures.json, preference
and its bound are in centimes. reference_alger.json gives the independent
frontier and decisions in all 38 original variables. The files Alger_15.json,
Alger_300.json and Alger_avant.csv describe the earlier implementation.
They do not enter the revised comparison.

In a separate MATLAB session with MATLAB as the working directory run
    lancer_portefeuille('equilibre')
    tester_enveloppe(100)
The first command measures the four methods on the portfolio. The second
checks the two-objective inequalities on 100 small problems. The two
folders named +calibre belong to separate experiments and must not be
placed on the search path simultaneously.

From the root of the supplement use Python with NumPy, SciPy and Matplotlib.
    python frontiere.py
    python controle_alger.py
    python verifier_portefeuille.py
    python figures.py
The first three commands check the frontier, the earlier observations and
the timed decisions. The fourth reads the CSVs and the independent frontier
and writes the five numbered figures and the statistical graphic to the
parent directory. All graphics are vector PDFs. Timing may vary by machine.


Implementation and replication notes

For the main sample the mrg32k3a streams have seeds 2026121501 for the
data and 2026121502 for execution order. Substream 100(g-1)+r corresponds
to configuration g in increasing order of p then n, replicate r from
1 to 30. There are floor(m*n/4+0.5)-n nonzeros outside the common row.
Generation redrew 59 local supports to satisfy row occupancy. The binary
study uses seeds 2026121591 and 2026121592 for data and order, with
the same substream rule. In both samples each method occupies each
relative position seven or eight times per configuration. The control
occupies each absolute position six times in the main study.

All implementations start with an upper bound computed in Calcul.m.
For a nonnegative resource system let s be the vector of column sums
and B the sum of the capacities. For any nonnegative scalar lambda,
d'x is at most lambda*B + sum_j u_j max(0,d_j-lambda*s_j). This follows
by adding lambda times the sum of the resource slacks. We use the lowest
floor among lambda = 0 and the positive ratios d_j/s_j for s_j>0 where
the integer products are safe. Otherwise we use the box bound alone.

For the packing search take k=floor(b_1/min_j A_1j). Each feasible
decision is represented by k sorted indices with a zero symbol for
unused positions. A prefix of length k-1 is ordered by nonincreasing
objective coefficient. Its score plus the last coefficient bounds the
score of every extension. We verify the remaining capacities and method
conditions before accepting a candidate. Preference ties are broken by
the criterion sum in the master. In a projection the sum has priority,
using a multiplier 1+k*(max(d,0)-min(d,0)), where the extrema are taken
over the whole vector including a zero. The bounded conformal search
checks structural coordinates between zero and the projected move.

The packing witnesses in temoins.m use coordinate directions, pairs,
the all-ones vector and 64 deterministic positive vectors. Greedy orders
use gain, gain per unit of the common resource, or gain adjusted for
positive preference. Only feasible points are retained. In lexico.m,
the general solver uses the combined objective a = Q*C'*1+d only when
max(abs(a))<=1e8 and abs(a)'*u<=1e11. Otherwise a second solve fixes
the optimal criterion sum. For two objectives, enveloppe.m interpolates
the endpoints at j/N for 1<=j<N. For positive ranges and k<=12 changed
coordinates, N is the minimum of 512, twice the smaller image range,
and floor(65536/2^k). Larger supports use the endpoints alone. On the
portfolio, five coordinates changed and 1,048 of 5,472 rounding candidates
passed feasibility checks, including duplicates. The endpoints, candidates
and inequalities are computed without using the reference frontier.
