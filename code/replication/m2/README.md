# Learning, commitment and regret

From this directory run `python3 -B code/verify.py` to regenerate this module. Run `sh replicate.sh` in the top folder to regenerate all modules and linked checks.

## Algorithm and conventions

- The pair order is always minus, plus. The prior is the probability of plus. One normalized welfare unit equals .05 original units per target jurisdiction. The calendar and fee budgets bind on every history.
- code/economy.py contains the synthetic source tables, fees, timing, political payoffs, capacity rules and all signal probabilities. code/solve.py calculates the rational upper envelope, replays the plans and checks the lower bound against the attaining lottery. code/boundaries.py derives the pilot price and vote tables. code/charter.py reduces and solves the commitment problem.
- code/independent.py and code/charter_check.py independently reconstruct the main solutions from scalar decision trees and the intersections of supporting lines. code/ties.py evaluates the first-action comparisons for closure values under reversed ties. code/verify.py generates the files below and stops on a failed assertion.
- No random seeds, simulations, external solvers, grid approximations or numerical tolerances are used in the optimization. Probabilities in strategies describe actual lotteries. Verification integrates them exactly. Each fraction in the JSON is an integer or a string readable by Python's fractions.Fraction. CSV displays use rounded decimals. The manuscript and TikZ illustration are typeset from the derived quantities, with graphical coordinates rounded for display.
- In this module A, H, P and W are audit, preliminary diagnostic, pilot and wait. In the paper the first two are D_a and L. The office names A and H are separate. F, R and O are the assisted filing, registry filing and no filing. M, N, X, G, B and U are amendment, refusal, authorized failure, good report, bad report and pending release. Lowercase g, b, u after a slash are late good, late bad and permanent loss. In a commitment tree P@z the displayed branches apply on the discretionary draw. Otherwise R must be submitted after the immediate record.
- A listed first action is one maximizer. Ties can have other solutions. The two plans in a minimax certificate can share an initial action and differ later. A zero mixture weight drops that component. Hard menu exclusions must be applied before optimization.

## Result index

| Files under results | Contents |
| --- | --- |
| ledger.json, controls.json | Historical pair, household and fiscal ledger, planner comparison, two stopping controls |
| kernel.json | Full primitive settings and the conditional decision after every immediate pilot record |
| base.json, independent.json | Base envelope with exact endpoints, policies, welfare and randomized minimax certificate |
| vote_grid.json | All seven political regions for one test date. The first listed political credit represents the entire lowest interval |
| fee_boundary.json | Affine policy coefficients and exact piecewise break-even fee |
| charter.json, charter_independent.json | Public binding probabilities, restricted menu, optimal policies and dual bounds |
| ties.json | Strict closure comparisons and the within-cell slope at both decisive priors |
| sensitivity.csv, variants.json | 35 scenarios. The JSON records overrides to the base configuration and every policy certificate |
| delay_reversal.json, common_error.json | Counterexample to a universal delay ranking and the common-error cutoff |
