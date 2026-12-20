# Repeated eligibility and adviser procurement

This module reproduces Sections 10–11 and Appendix F. Every input is synthetic. Python 3.10 or later suffices. Use the standard library, keep assertions enabled and run from the top folder of the code. The command `sh replicate.sh` there reruns all modules; it needs no TeX installation.

## Run an individual decision

```sh
python3 -B replication/revisions/run.py flow R 1 --g 3/4 --d 0 --expires 4
python3 -B replication/revisions/run.py flow F 1 --g .38 --d 1
python3 -B replication/revisions/run.py prior --office AH --menu fixed --fee .20
python3 -B replication/revisions/run.py prior --office H --criterion firstvote
python3 -B replication/revisions/run.py game --menu choice --band 0 .41923
python3 -B replication/revisions/run.py report --error .10
```

These commands print JSON to standard output. They leave the stored certificates intact. Use the corresponding subcommand followed by --help for optional inputs. Probabilities and fees take decimal strings or fractions. All optimization and value comparisons use fractions. Plotting and the displayed tables use rounded values.

## Interpret a flow

Use flow with the initial channel R or F and the true persistent cause 0 or 1. Cause 0 favors R. The order throughout these files is **(0,1)**. Time is measured in quarters. One normalized monetary unit equals .05 original units. The initial state is active, with no outstanding record.

| Option | Meaning and benchmark |
| --- | --- |
| --beta, --d | .9 discount factor, zero extra quarters before the first record can be used. Each block lasts 1+d quarters. |
| --g, --s | .75 probability of a cut following a valid petition, .8 probability of a linked record. The code uses s for the linkage parameter denoted by the script letter ell in the paper. It is independent of past refusal success. |
| --e, --z | .01 share of the next first-quarter other-group income at stake and .10 effort cost per share in original units. |
| --r, --a, --c | One attempt per suspended block, .5 probability of verification conditional on an attempt, .2 cost per attempt. A failed check provides no evidence. |
| --kappa | .1 per change of eligibility at the start of the new block. |
| --expires K | Optional integer number of protected blocks before review resumes. The permanent certificate is the benchmark. |

Transition entries are the avoided other-group income loss in original units, the appeal probability and the suspension hazard. All ledger fields except firstvote are normalized discounted quantities or rates. firstvote measures initial approval mass. Coverage counts all eligible claims in the assigned jurisdiction. Missed claims equal one minus coverage, and persistence equals one minus adoption. Excluded counts the remaining missed share. Net equals twice eligible plus other plus treasury. The latter two already include the true cost of effort, checks and changes. Moves counts both directions. The two discounted counts of checks and changes happen to coincide in some examples. They are calculated separately.

## Interpret the initial investigation

* The initial research clock and budget are --dates and --budget, with defaults 3 and 9. Both are integers. The field price --fee defaults to 1/5 annuity units in a separate appropriation per appointment. Eligibility review fees are dated flows. The research line is already an annuity equivalent. The menu keeps the same screening and contact charges as Section 9, with two causes and no generation or duplicate remedy.
* Use --menu fixed, slow, fast, guard or slow_guard for a given review schedule. Use choice to make all five available after investigation. An initial O retains the concession. R_guard means registry filing at the fast gain with external follow-up, denoted by a starred R in the paper. The suffix fixed means no subsequent changes. See the discovery module for the record alphabet and the rules distinguishing a missed contact from an explicit refusal.
* In prior mode --t gives the known probability of 0, default 1/2. Choose net or firstvote as the objective. The policy still carries its actual group welfare under an approval reward. Ties follow the order of the policy menu. In game mode --band sets the range of t. Each fixed law governs a complete investigation and every subsequent renewal.
* Report mode fixes the purchase and question in advance. For a private design lottery see [the final module](../final/README.md). In report mode --error is the total permitted deviation in index units. The output brackets a balanced cutoff, best residual loss and break-even fee. Report mode uses the five charters, three dates, nine points and the specified appointment premium.

## Regenerate just this module

Keep the neighboring discovery and drift modules. The prior control reads replication/discovery/results/workflows.json. If all generated files have been removed use the top-level command.

```sh
for check in controls independent generate verify expiry figures
do
  python3 -B "replication/revisions/$check.py"
done
```

| Results or proof | Files |
| --- | --- |
| Delay, concealment, correlation and variance controls | controls.py |
| Theorems 28–29 | renew.py and results/renewal.json. independent.py solves the quarterly occupancy system separately and compares seven outputs over 756 input combinations. |
| Proposition 10 | expiry.py and results/expiry.json. Eighty direct continuation equations check the finite protection calculation. |
| Adviser and group accounts | plans.py and results/choice.json. Each regime includes both zero and .20 fees, the full game and the known equal prior, no-research and approval comparisons. |
| Theorem 30 | boundary.py and results/premiums.json. Each step lists the tested fee, surplus, expected local use and an attaining tree. results/ablation.json changes the renewal menu in isolation. |
| Theorem 31 | results/audit.json includes ten optimal lines, report intervals and an attaining lottery after either answer at .41923 and at .5. Forty-four bisections enclose the optimum. |
| Export and verification | generate.py writes the main files. verify.py reopens and verifies 176 strategy and adverse-law certificates, the premium interval, price ties and restricted-menu comparisons. |
| Figures 8 and 9 | figures.py generates figures/renewal.tex and figures/report.tex. |

For a game, **ts** stores the interval endpoints in increasing order. **oracle** holds informed endpoint values. **common** compares each office with the best informed office. **within** compares each with its own informed envelope. **standalone** permits a lottery over A and H. **lottery** permits all three. In each answer, **plans** lists positive weights, office, two cause values and an executable policy tree. **groups** lists conditional ledgers. **average** is the half-and-half summary, which may be outside a restricted interval. Mix groups with actual weights (t,1−t) to evaluate an admissible law. **pay** stores values at ts, **floor** their minimum, **adverse** the dual weights on ts and **prior** the corresponding mean. The certificate verifies that no complete policy beats the indicated mixture at those weights.

No simulations are used to establish the guarantees.
