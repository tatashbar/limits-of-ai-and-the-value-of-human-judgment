# Programs

This folder holds the programs behind the computed statements of the paper, their saved results, and a second,
separately written set of check programs. All paths in this file are relative to the folder `code/` of the
repository; from the repository root put `code/` in front.

- `replication/`: the programs that compute the results, with their saved results (`results/` folders and four JSON
  files at the top of `replication/`). They are written in the Python 3 standard library only and use exact rational
  arithmetic (`fractions.Fraction`) for every optimization, comparison and certificate. No program uses a random seed
  for an optimization, a simulation, an external solver or a numerical tolerance. One test generator
  (`check_id8.py`) draws test releases with the fixed seed 7318.
- `replicate.sh`: reruns every program of `replication/` in dependency order and rewrites the saved results and the
  generated TikZ inputs in `figures/`.
- `figures/`: TikZ inputs of the figures and two tables as produced by the programs (`nodes.tex`, `priors.tex`,
  `curves.tex`, `balanced.tex`, `fees.tex`, `discovery.tex`, `renewal.tex`, `report.tex`), and three hand-drawn TikZ
  figures (`fee.tex`, `profile.tex`, `regions.tex`) that two check programs read as data.
- `figure_scripts/`: the scripts that draw the figures of the paper in black and grey from the formulas and exact
  values of the text (matplotlib; byte-reproducible PDF output).
- `independent_checks/`: check programs written from the text alone, without reading or running the programs in
  `replication/`. Each prints its comparisons and ends with `RESULT: PASS`. Saved outputs are in `outputs/`.

All economies are synthetic. One normalized (dynamic) welfare unit equals .05 original units. Statement numbers below
are those of the paper (Theorems 1 to 12 and Propositions 1 to 7 in Sections 2 to 9, Theorems 28 to 32 and
Proposition 11 in Sections 10 and 11, Theorems 13 to 27, Propositions 8 to 10 and Corollary 1 in the appendices).

## How to run

Python 3.10 or later. Keep assertions enabled: never run with `-O`. From the folder `code/` (or from the repository root as
`sh code/replicate.sh` and `sh code/independent_checks/run_all.sh`):

```sh
sh replicate.sh                      # all programs of replication/, about 11 minutes in all
sh independent_checks/run_all.sh     # all independent checks, about 35 minutes in all
```

A program of `replication/` stops with an `AssertionError` if any check fails. The programs of `replication/` import
neighbouring files, so run them as `python3 -B <path>` (not with `-I`). The independent checks run with
`python3 -I -B <name>.py` from their own `code/` folder; some of them need numpy, scipy and sympy, the figure scripts
need matplotlib. Run times were measured on a laptop; they are rough.

After `sh replicate.sh` every regenerated JSON, CSV and TikZ file is byte-identical to the saved one (on Windows,
Python writes the rewritten files with CRLF line ends; the content is otherwise identical).

## Exact and floating-point results

- Everything in `replication/` is exact: values, breakpoints, lotteries and regrets are fractions, stored in JSON as
  integers or strings readable by `fractions.Fraction`. Decimals in the CSV files, in printed lines and in the TikZ
  coordinates are rounded for display only. Where a minimum along a curve is enclosed (welfare floors in
  `r2/certify.py`, `r2/archive.py`), the enclosure is a pair of rational bounds at most 10^-12 apart.
- In `independent_checks/` most programs are exact. Floating point is used in: `random_releases.py` (linear programs,
  tolerance 10^-8), `sampling.py` (locating the least sample size; the decisive powers at n-1 and n are exact),
  `c08_game.py`, `check_s8_price.py`, `check_s8_procure.py`, `check_s9_robust.py`, `check_D_sensitivity.py` and the
  game solvers `inv_game.py`, `pilot_game.py` (linear programs that propose lotteries, followed by exact or 10^-9
  certificates), `lagchecks.py` and `check_D_archshift.py` (root locations with numpy, symbolic identities with
  sympy), `pricing.py` (orientation only; the game is then solved exactly).

## replication/ by module

Paths in this section are relative to `code/replication/`.

Run order and run times as in `replicate.sh`.

### m1: identification, evidence design, sampling (Sections 2 to 4, Appendix A)
- `m1/code/verify.py` (about 6 s; run from `replication/m1`): Theorems 1 and 2 (sets I, J, B, R, the profile, the
  cutoff 11/80, Figure 1 vertices), the sensitivity cases of Appendix A.4, the 128 evidence designs of Theorem 3 and the
  design table of Section 3.5, Proposition 1 and the one-audit numbers, the pooled audit of Appendix A.3 and Corollary 1,
  the payment ledger, and the sample sizes of Theorem 13. Writes `m1/results/*.json`. Uses `bounds.py` (closed-form
  bounds calculator; `python3 code/bounds.py example.json` for a new release), `binomial_audit.py` (exact binomial
  tests) and `reconstruct.py` (separate integer enumeration on a 100-case lattice).

### m2: the dynamic model, direct office (Section 5, Appendix B)
- `m2/code/verify.py` (about 10 s; run from `replication/m2`): the plan-vector recursion of Theorem 5 and its
  certificate (ten prior intervals, regret, lottery), the record table of Section 5.9, Theorem 6 (seven vote regions,
  `vote_grid.json`), Theorem 7 (fee planes and break-even fee, `fee_boundary.json`), Theorem 14 and Appendix B.2
  (commitment charters, `charter.json`, `charter_independent.json`, `ties.json`), the 35 sensitivity settings of
  Appendix B.3 (`variants.json`, `sensitivity.csv`), the delay reversal and the common-error cutoff. Uses
  `economy.py`, `solve.py`, `boundaries.py`, `charter.py`, and the separate scalar solvers `independent.py`,
  `charter_check.py`, `ties.py`.

### m3: review procedures, offices, rewards (Sections 4 to 6)
- `m3/code/verify.py` (about 30 s; run from `replication/m3`): Theorem 4 (`static.json`), Theorems 9 and 10 (accuracy
  regions, `accuracy.json`; fee and accuracy polygon, `fee_region.json`), Proposition 5 (refusal-only and late
  cutoffs), Theorem 12 and Propositions 6, 7 (proxy rewards and refusal labels, `reward.json`,
  `reward_enumeration.json`), the 24 office scenarios (`comparisons.json`, `sensitivity.csv`, `additional.json`); writes
  `figures/curves.tex` (Figure 4). `m3ind.py` and `m3cross.py` are separate scalar solvers.

### Programs at the top of replication/
- `bridge.py` (about 2 s): reconciles the three modules; Theorem 11 (prior regions at accuracy .8: 10, 11, 12 active
  lines, 24 nodes, largest gain 444615608777463/57508225000000000) and the Appendix G.1 table; checks the 21 matched
  scenario rows (20 distinct settings, 150 interval records) between the m2 and m3 solvers. Writes `linked.json`.
- `illustrate.py` (under 1 s): Figure 5 and the Appendix G.1 table (`figures/priors.tex`, `figures/nodes.tex`), the
  switching gain .00102840672.
- `continuous.py` (about 2 s): Theorems 15 and 16 (seven laws, regrets, abstention cutoffs 11/24 and 85781/176112).
  Writes `continuous.json`.
- `check_id8.py` (4 s), `check_dynamic8.py` (6 s), `check_office8.py` (6 s): separate exact re-solutions of Sections
  2 to 4 and Appendix A, of Section 5 and Appendix B, and of the office comparisons (Theorems 4, 9 to 12, Proposition 5).
- `check_coupled8.py` (1 s), `check_drift8.py` (1 s): Theorems 15 and 16 from the primitives.
- `check_independent8.py` (2 s): Theorem 17 for 1 to 32 labels (exactly 2m+1 strict reversals).
- `drift.py` (about 35 s): the table of Appendix C.4 (exact rational simplex; eleven allowances, three offices).
  Writes `drift.json`. `verify_drift8.py` (about 40 s) checks every certificate separately.
- `check_margins.py` (under 1 s): the audit-only prior band and the interval [0,.165] of Section 6.5. Writes
  `check_margins.json`.

### r2: decisions under incomplete evidence (Section 8, Appendix D)
- `broadcheck.py` (1 s): Theorems 18 and 19 and the table of Section 8.3, the bound 6/175.
- `independent.py` (1 s): separate recursion; the vertex enumeration over all 792 bases; the two reversal laws.
- `incidence.py` (about 25 s): household and fiscal ledger of Section 8.9.
- `generate.py` (about 40 s): with `choice.py` (finite games), `certify.py` (Bernstein certificates along all chords)
  and `bounds.py`: Section 8.4 reversal table, the balanced table (Appendix D.5, Theorem 21), the office table of
  Section 8.6 and the lottery table of Section 8.7, Theorem 22 at eta = 0, .05, .25, .5, 1. Writes
  `r2/results/certificates.json`.
- `sensitivity.py` (about 35 s): Theorem 22 for all eta in [0,.05] (twenty closed intervals, rational margins);
  writes `r2/results/sensitivity.json`.
- `archive.py` (5 s): Theorem 23 and the table of Section 8.8; writes `r2/results/archive.json`.
- `table.py` (under 1 s): `figures/balanced.tex` and `figures/fees.tex` (Figure 6).

### discovery: investigation (Section 9, Appendix E)
- `control.py` (3 s): the two-test control of Appendix E.6 (291 plans, 162 compulsory).
- `recheck.py` (1 s): separate transcript calculation of the benchmark.
- `generate.py` (about 30 s): with `discovery.py`, `ledger.py`, `regions.py`: Theorem 24 and the budget table,
  Proposition 9 and the contradiction table, the household table, Theorem 25 (`regions.json`, with each segment
  midpoint checked by rebuilt household accounts), Theorem 26 (`incentive.json`), all variants (`workflows.json`).
- `robust.py` (about 50 s): Theorem 27 and the table of Section 9.10 (`robust.json`, exact strategy mixtures,
  adverse laws, the cutoff certificate).
- `figures.py` (under 1 s): `figures/discovery.tex` (Figure 7). `run.py`: one decision on demand (see the module
  README).

### revisions: renewal and procurement (Sections 10 and 11, Appendix F)
- `controls.py` (under 1 s): Appendix F.1 (delay threshold, concealment, shared errors).
- `independent.py` (6 s): Theorems 28 and 29 by a separate quarterly occupancy system (756 cases).
- `generate.py` (about 20 s): with `renew.py`, `plans.py`, `boundary.py`: the renewal tables (`renewal.json`), the
  office and charter games of Section 11 (`choice.json`), the field prices of Theorem 30 (`premiums.json`), Theorem 31
  (`audit.json`: ten lines, 44 exact bisections).
- `verify.py` (about 14 s): reopens and verifies 176 strategy and adverse-law certificates, the strict interval of
  Theorem 30 and the ablations (`ablation.json`).
- `expiry.py` (1 s): Proposition 10 (80 continuation equations, `expiry.json`). `figures.py` (1 s):
  `figures/renewal.tex`, `figures/report.tex` (Figures 8 and 9). `run.py`: one decision on demand.

### final: separate checks of the whole text
- `identification.py` (5 s), `dynamics.py` (10 s), `robust.py` (11 s), `discovery.py` (23 s), `feedback.py` (2 s),
  `integration.py` (25 s): separate re-solutions of Sections 2 to 4, Section 5, Section 8 (including the Theorem 22
  certificates by exact sign tests of the cubic chords), Section 9, Section 10 and Section 11.
- `private_audit.py` (about 4 minutes): Theorem 32, the 55 by 47 game and all price ranges; writes
  `final/results/private_audit.json`. `verify_private.py` (5 s) checks both sides of every certificate without a
  solver.

Each module folder has a README with input conventions and the meaning of every saved result.

## independent_checks/

Programs written from the text alone, under `code/independent_checks/<group>/code/`; run each from that folder.
Run times on a laptop. The saved outputs equal a fresh run line for line, except line 2 of
`section_5_appendix_C/outputs/c03_joint.txt`, which is a timing and changes from run to run.

### sections_1-4_appendices_A-B
- `bounds.py` (8 s): Sections 1 to 3, Theorems 1 and 2, Proposition 1, Appendix A.4. `random_releases.py` (22 s): Theorems
  1 and 2 on 1,500 random releases (floating-point LP). `designs.py` (2 s): Theorem 3 and the design table (128 subsets).
  `screening.py` (2 s): Section 4 and Theorem 4. `sampling.py` (about 1 minute): Theorem 13 table. `pooling.py` (2 s):
  Appendix A.3, Corollary 1. `appendix_b.py` (9 s): every number of Appendix B (uses `dynamic.py`, an exact solver of
  Section 5). `intro_claims.py` (1 s): Section 1 numbers.

### section_5_appendix_C
- `model5.py`, `joint5.py`: exact models of Section 5 and of Appendix C. `c01_base.py` (1 s): Sections 5.2 to 5.10.
  `c02_vote_fee.py` (22 s): Theorems 6 and 7. `c03_joint.py` (about 70 s): Theorem 9. `c04_global.py` (about 2
  minutes): Theorem 10. `c05_priors_regret.py` (1 s): Theorem 11 and the regret table. `c06_late.py` (18 s):
  Proposition 5. `c07_jointlaw.py` (3 s): Theorems 15 and 16. `c08_game.py` (about 50 s): table of Appendix C.4.
  `c09_independent.py` (30 s): Theorem 17. `c10_figures.py` (14 s): the data of Figures 2 to 5 (reads `figures/`).

### sections_6-7_10-11_appendices_F-G
- `pilot_dp.py` (1 s): the Section 5 model. `sec6_checks.py` (21 s): Section 6. `sec7_table.py` (6 s): Section 7.
  `renewal.py` (4 s, with `renewal_lib.py`): Section 10, Theorems 28 and 29, Proposition 10. `procure_checks.py`
  (about 90 s, with `procure.py`): Sections 11.1 to 11.3, 11.9, Theorem 30. `procure_extra.py` (5 s): end of the proof
  of Theorem 30. `pricing.py` (about 2 minutes): Theorems 31 and 32, Sections 11.4 to 11.8, Appendices F.5, F.6.
  `lagchecks.py` (6 s): Appendix F.1. `appG_nodes.py` (3 s): the Appendix G.1 table.

### sections_8-9_appendices_D-E
- `pilot_model.py`, `pilot_game.py`, `inv_model.py`, `inv_game.py`: models and game solvers.
  `check_D_wide_validate.py` (1 s): Section 8.3, Theorems 18, 19. `check_D_archshift.py` (22 s): Theorem 23, Section 8.8.
  `check_s8_numbers.py` (24 s): Sections 8.2, 8.4, 8.9, Appendix D numbers. `check_s8_price.py` (3 minutes), `check_s8_procure.py` (4 minutes):
  Sections 8.6, 8.7 (lower bounds exact by game, upper-bound inequality tested numerically on all chords).
  `check_D_sensitivity.py` (about 12 minutes): Theorem 22, second part (lower-bound games at the twenty points).
  `profile_polytope.py` (7 s): vertex counts 7, 64, 64. `check_s9_investigation.py` (38 s): Sections 9.3 to 9.6, 9.8, 9.9,
  Theorems 24, 26, Proposition 9, Appendix E.6, E.7. `check_s9_regions.py` (27 s): Theorem 25, Figure 7.
  `check_s9_robust.py` (2 minutes): Section 9.10, Theorem 27.

## figure_scripts/

Run from the folder `code/` as `python3 -I -B figure_scripts/<name>.py`; each writes a PDF into `code/figures/`
(`profile.pdf`, `joint_office_fees.pdf`, `investigation_gain_regions.pdf`, `h_fig8_renewal.pdf`, `h_fig9_report.pdf`),
byte-identical to `paper/h_fig1_profile.pdf`, `paper/h_fig6_joint_office_fees.pdf`,
`paper/h_fig7_investigation_gain_regions.pdf`, `paper/h_fig8_renewal.pdf` and `paper/h_fig9_report.pdf`. Needs
matplotlib; all text in the figures is set in Computer Modern (the `cmr10` font that matplotlib ships).
- `profile_figure1.py`: Figure 1 (least attainable welfare in the coarse release).
- `joint_office_fees_figure6.py`: Figure 6.
- `investigation_gain_regions_figure7.py`: Figure 7.
- `renewal_report_figures8_9.py`: Figures 8 and 9 (checks the plotted regrets; ends with `RESULT: PASS`).
