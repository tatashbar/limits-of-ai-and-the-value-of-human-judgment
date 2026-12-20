# Submission procedures and rewards

From this directory run `python3 -B code/verify.py` to regenerate this module. Run `sh replicate.sh` in the top folder to regenerate all modules and linked checks.

## Code map

| File in code | Purpose |
| --- | --- |
| economy.py | Common primitive tables, payoffs, cost and calendar rules of Section 5 |
| institutions.py | Voting, disclosure, delivery and evidence transitions for the procedures in this paper |
| solve.py | Policy envelopes as a function of the prior, plan replay and randomized minimax certificates |
| regions.py | Exact policy envelopes in review accuracy, fee and reward weight, plus training sample probabilities |
| m3cross.py | Independent static calculations, repeated reversals and public versus binding review |
| m3ind.py | Independent scalar calculation of all initial choices at six accuracies for six individual procedures and limits at political ties |
| verify.py | Numerical checks, exact intersections, fee polygons, separate enumeration of reward competitors, scenario runs and output generation |

## Reading the results

The prior is the probability of the plus economy. Ordered pairs of state-specific quantities are minus, plus. A unit of normalized welfare corresponds to .05 original units per target jurisdiction. Fractions in the JSON are integers or strings readable by Python's fractions.Fraction. A plan records one optimal choice when more than one is available. Randomization weights in the minimax certificates are implemented lotteries.

A, H and AH denote the direct, public-review and joint offices. In the main policy trees, D is the historical audit, L the preliminary diagnostic and W a wait. A pilot is named by its procedure. R, F and O are registry filing, assisted filing and no filing. M, N, X, G, B and U record amendment, refusal, failure to execute, good receipt, bad receipt and pending release. In the independent scalar check A and H denote audit and diagnostic actions and P denotes the pilot for the specified procedure.

In an affine result row, the value at x is a + b x. The plan is active on the interior of interval. The pair limits gives its values at those two endpoints by continuity from within the interval. The pair end_values evaluates the same line over the entire underlying cell. For a reward blend this pair is welfare and the raw proxy score. At a political boundary use exact_votes for the actual tie decision. An open endpoint in the diagram can differ from the value at the tie.

| Files under results | Contents |
| --- | --- |
| static.json, historical.json | Fixed rates, endogenous screening examples and the two historical tables |
| accuracy.json | Accuracy regions, affine policies and exact political ties for the main offices and four other procedures |
| independent.json | Independent first-action values and political boundary checks |
| fee_region.json | Fee and accuracy planes, vertex checks, values by diagnostic result and the break-even fee |
| reward.json, reward_enumeration.json | Procedure outcomes, refusal labels, mixed objectives, competing plans and first welfare losses |
| comparisons.json, sensitivity.csv | Exact policies and regret certificates across 24 settings and a rounded summary of each |
| additional.json | Further policy and regret results for private, binding, refusal-only and delayed review |
