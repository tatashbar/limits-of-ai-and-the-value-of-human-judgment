# Identification and sampling

From this directory run `python3 -B code/verify.py` to regenerate this module. Run `sh replicate.sh` in the top folder to regenerate all modules and linked checks.

## Use the bounds calculator

Make a copy of example.json, edit that copy, then call `python3 code/bounds.py my_release.json`. The verification suite uses the original example. Use decimals in quotes or fractions such as "3/5". The calculator expects population releases, in shares of all offered cases within one stratum.

| Input | Meaning |
| --- | --- |
| u, z, e | Approval share, delivery-flag share, maximum total flag disagreement |
| lo, hi | Population accuracy bounds, including refused and failed cases |
| tA, tF | Lower posterior on approval, upper posterior on refusal |
| d1, d0 | Timely true R delivery reports, by state 1 and 0 |
| f1, f0 | Timely F reports, by state 1 and 0. State 1 means a harmful fallback |
| G, L, H, K | Positive magnitudes in the welfare table in Section 2.3 |
| cost | Offer cost even when delivery fails |

The main voting class requires 0 ≤ tF ≤ the official's cutoff ≤ tA ≤ 1. The program also accepts tA=0 and tF=1 to remove the voting restrictions for diagnostic and compulsory cases. It checks numerical consistency with the supplied inequalities. It does not validate a model's economic interpretation. Implausible primitives give an input error. Inconsistent releases return empty intervals. For consistent records, signs lists all attainable signs and nonharm tests a weak inequality. The cutoff is in units of all offers. Intersect the cap with the feasible R interval before using it. Divide by the refusal share only when that share is positive.

## Files and checks

| File under results/ | Reproduced quantity |
| --- | --- |
| binary.json | Both benchmark tables, monotone lower bound and positive-value cutoff |
| scenarios.json | Inputs, extrema, witnesses and exact slope changes for Figure 1 and the sensitivity cases |
| paired.json | Two observationally equivalent economies with opposite signs |
| designs.json | Each of the 128 exact audit bundles at the common reading, endpoint witnesses, uniform test and minimal sets. Empty key denotes no purchase |
| reconstruction.json | Independent enumeration in counts per hundred, with deletion witnesses |
| sampling.json | Sample sizes, boundary randomization, adjacent powers and lower tails |
| subsidy.json | Household, fiscal, exclusion and weighted incidence calculations |
| pooling.json | Pooled ambiguity and the breakpoints of the exact allocation |
| comparisons.json | The external observation, authority change and charged evidence costs |

The main solver in code/bounds.py uses the proved extrema. code/verify.py independently solves four-dimensional systems of active constraints and tests all inequalities. code/reconstruct.py evaluates six-cell economies directly and can also be run alone. code/binomial_audit.py uses integer binomial weights and binary search for the least admissible size. All sign, vertex, size and power decisions are exact. Sampling powers and probabilities are converted to floating point for display after the comparisons. There are no numerical tolerances, stochastic optimizers, time limits, simulated samples or random seeds. Figure 1 is native TikZ, with its vertices checked against the calculated profile.

No outside dataset is needed.
