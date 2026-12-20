# Reproducing Section 9 and Appendix E

All cases are synthetic. Use Python 3.10 or later with the standard library and assertions enabled. Run commands from the top folder of the code (the folder that holds `replication/`). Use `sh replicate.sh` for all numerical results and the generated TeX inputs. No network requests or external optimizer are needed.

## One decision at a time

```sh
python3 -B replication/discovery/run.py --help
python3 -B replication/discovery/run.py --office AH --budget 10 --dates 3
python3 -B replication/discovery/run.py --office AH --budget 9 --waive-null
python3 -B replication/discovery/run.py --office AH --both
python3 -B replication/discovery/run.py --new 1/3 --stale 1/4 --reach 1 --q 1/3
python3 -B replication/discovery/run.py --robust --ordinary 1/3 1/3
python3 -B replication/discovery/run.py --robust --range 0 1/4
```

The commands print JSON without changing the archived outputs. Pass probabilities as fractions or decimal strings. Keep the model files together. The solver imports the exact matrix game routine from replication/drift.py.

| Input | Meaning |
| --- | --- |
| --office | A has in-house search, H has in-house field inquiry and AH has both. All have the same filing rights. |
| --budget, --dates | Nonnegative integers. One budget point is .01 dynamic welfare units. One welfare unit is .05 original units. Each elapsed date multiplies remaining capacity by .96. Research bills are paid in full. |
| --new | Prior probability of cause 2. Each of the other causes receives half the remainder. |
| --stale | Probability of a common obsolete key affecting both file batches. |
| --reach, --q | Multiplier on the route-specific probability of reaching a claimant and verification probability for the + contract. The paper varies the latter from 1/4 to 1. The − contract remains at 1/4. |
| --screen, --handoff, --lag | In-house search price, ordinary switch price and extra dates used by a switch. The separate disagreement charge remains one point. |
| --waive-null | Release the disagreement reserve when switching to a screen after a missed contact or refusal. |
| --both | Require both the field appointment and a screen on every path. An infeasible charter raises an error. |
| --robust | Compare all voluntary offices over a set of laws. This mode replaces the single office and prior settings. |
| --ordinary L H, --max-new U | Bound p0 between L and H and p2 above by U, with p1 the remaining probability. Without these flags all cause frequencies are allowed. |
| --range L H | In robust mode use the closed interval of stale probabilities from L to H. Otherwise the robust game uses the single value supplied by --stale, default 1/4. |

## Read a policy

Each branch is an action mapped to a dictionary of observable outcomes and further actions. A string ends the investigation. R renews documentation, F files for assisted payment, R2 submits the rewrite and O retains the concession. Causes 0, 1 and 2 respectively favor R, F and R2. G returns add and prepares R2 without a signal. S returns a top label 0, 1 or 2. The single local appointment is either U, an open inquiry, or Qi, a test of cause i. A suffix + or - indicates the verification contract. Outcomes miss and refuse distinguish failure to reach anyone from explicit refusal. Prefix v means verified and p provisional, followed by a cause or a Y/N answer. A provisional record never reveals whether the answer was true. The recursion chooses one attaining plan in case of ties.

The fixed-prior output gives the expected value, the net welfare vector conditional on causes (0,1,2), the tree, the conditional settlement records and their average. Filing success is separate from adoption and payment. The average of detected is the **joint** probability of a change and a correct filing. Divide by p1+p2 to obtain the conditional rate when this sum is positive. For a false-alarm rate read false_alarm in conditional row 0. The average false_cost is already weighted by the prior. It measures the difference from a correct filing on that date before common research charges. Do not subtract this amount again.

The settlement equation is net = 2 × eligible + other + treasury. Coverage uses the three eligible claims at assignment as its denominator. Missed equals persistence plus exclusion. The spend field measures investigation costs. Fees include ordinary preparation as well. The generated field indicates whether the extra remedy has become executable by any route. Targeted indicates a question aimed at the actual cause. Validated records the verification of any reply.

## Rebuild this module

With replication/r2/results/sensitivity.json present, the following reruns just this extension. If rebuilding without any generated outputs use `sh replicate.sh`.

```sh
for check in control recheck generate robust figures
do
  python3 -B "replication/discovery/$check.py"
done
```

| Program or result | How to use it |
| --- | --- |
| discovery.py, ledger.py | Model, field incentives, conditional screen probabilities, feasible plans, backward recursion and household accounts. The ordered screen law integrates over the one common stale event. |
| control.py | Exhaustive two-test check over the common-error and price regions. |
| recheck.py | Separate transcript calculation using joint probabilities and end-of-path bills. generate.py compares feasible first-action values in the benchmark sweeps and optimal values at the prior and file-quality nodes. |
| generate.py → results/workflows.json | base includes every first action. budget holds 0 through 21 at three dates. deadline holds 0 through 4 at ten points. variants covers prices, reliability, reserves, timing and participation. A null entry is infeasible. swap relabels schedules. wrong uses the prior (.6,0,.4) with perfect linkage or a permanently stale index. disclosure_control reads the earlier pilot values. |
| regions.py → results/regions.json via generate.py | For new, stale and reach, each curves entry has the left and right endpoints, values of the active plan evaluated at parameter 0 and 1, then its tree. Interpolate those two values at the actual parameter. Each nodes row gives the parameter, A, H, AH and the gain over the better standalone office. |
| results/incentive.json | Interpolation nodes, signed weights and optimizing responses for the Bernstein coefficient bounds in E.3. The weights are linear functionals and need not be probability distributions. |
| robust.py → results/robust.json | Exact strategy mixtures, adverse laws, bounds and the determinant and response check for Theorem 27. |
| figures.py → figures/discovery.tex | Editable Figure 7 from the breakpoints in regions.json. Only plotting coordinates are rounded. |

## Read the robust certificates

The cases fixed and zero hold the stale probability at 1/4 and 0. The cases quarter and full use [0,1/4] and [0,1]. The cases linked, low and high use p0 equal to 1/3, at most 1/2 or at least 1/2 with the stale probability fixed at 1/4. The band case uses p0 in [1/4,1/2], p2 at most 1/3 and staleness in [0,1/2]. The cutoff record is the sharp upper-endpoint certificate with unrestricted frequencies.

Read columns in the order listed in points. Each entry contains the stale probability and a frequency vector in order (0,1,2). For the full simplex at fixed reliability the pure columns occur in order 2,1,0. The oracle vectors give the informed office values by column. Common uses the column maximum over those vectors. Within uses the informed value for the same office. Standalone permits a lottery over A and H. Lottery permits all three. Carry evaluates the original equal-prior plans without reoptimization.

For a solved game, plans lists each positive weight, office, column payoff vector and executable tree. Their weighted sum is pay. Its minimum is floor. The largest gap between the relevant informed vector and pay is regret. The dual weights in adverse yield the same loss after finding the best unrestricted response by recursion. This last test rules out profitable omitted policies. All fractions in the JSON can be read with Python's fractions.Fraction.
