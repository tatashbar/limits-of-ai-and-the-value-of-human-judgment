# The Limits of AI and the Value of Human Judgment in Economic Policy

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

The Limits of Economic Policy — Research Series, Paper VIII. The series has eleven papers, all work in progress; for the most recent version of each, check its GitHub repository:

- Paper I: [The Limits of Economic Reform: Political Implementability, Private Information, and Credible Compensation](https://github.com/tatashbar/limits-of-economic-reform), DOI 10.5281/zenodo.25374272
- Paper II: [The Limits of Rational Expectations: Belief Misspecification, Equilibrium Robustness, Learning, and Welfare](https://github.com/tatashbar/limits-of-rational-expectations), DOI 10.5281/zenodo.25374124
- Paper III: [The Limits of Policy Counterfactuals: Partial Identification, Strategic Interaction, and Optimal Experimentation](https://github.com/tatashbar/limits-of-policy-counterfactuals), DOI 10.5281/zenodo.25372833
- Paper IV: [The Limits of Economic Aggregation: Heterogeneous Agents, Policy Switching, and Sharp Approximation Bounds](https://github.com/tatashbar/limits-of-economic-aggregation), DOI 10.5281/zenodo.25400047
- Paper V: [The Predictive Limits of Nash Equilibrium: Learning, Information, and Equilibrium Selection](https://github.com/tatashbar/predictive-limits-of-nash-equilibrium), DOI 10.5281/zenodo.25400049
- Paper VI: [The Limits of Market Stability: General Equilibrium and Optimal Price Adjustment under Information Delays](https://github.com/tatashbar/limits-of-market-stability), DOI 10.5281/zenodo.25400051
- Paper VII: [The Limits of Mechanism Design: Communication Constraints, Payment Caps, and Welfare in Multi-Item Auctions](https://github.com/tatashbar/limits-of-mechanism-design), DOI 10.5281/zenodo.25400054
- Paper VIII (this repository): [The Limits of AI and the Value of Human Judgment in Economic Policy](https://github.com/tatashbar/limits-of-ai-and-the-value-of-human-judgment), DOI 10.5281/zenodo.25435012
- Paper IX: [The Unobservable Foundations and Limits of Macroeconomic Policy: Joint Identification of Natural Interest Rates, Potential Output, Fiscal Capacity, and Optimal Stabilization](https://github.com/tatashbar/unobservable-foundations-and-limits-of-macroeconomic-policy), DOI 10.5281/zenodo.25574584
- Paper X: [The Distributional Foundations and Limits of Macroeconomic Policy: Household Heterogeneity, Wealth–Earnings Dependence, and Optimal Monetary and Fiscal Policy](https://github.com/tatashbar/distributional-foundations-and-limits-of-macroeconomic-policy), DOI 10.5281/zenodo.25574816
- Paper XI: [The Limits of Monetary Diagnosis: When the Gaps Are Unknown but the Policy Is Clear. Natural Interest Rates, Potential Output, and Fiscal Capacity under Debt-Service Feedback](https://github.com/tatashbar/limits-of-monetary-diagnosis), DOI 10.5281/zenodo.25577768

Tohid Atashbar. Version 1.1, 23 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25435012 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.25579562

## What this is

A paper (`paper/limits_of_ai_and_the_value_of_human_judgment.pdf`, with its LaTeX source `paper/limits_of_ai_and_the_value_of_human_judgment.tex`, one file with the reference list inside, and the nine figures `paper/h_fig1_profile.pdf` to `paper/h_fig9_report.pdf` that it includes; the TikZ sources of Figures 2 to 5 are in `paper/figure_sources/`), the programs that recompute the numbers of the paper and test its theorems on examples (in `code/`), and their saved outputs. `CHANGES.md` records the versions. `code/replication/` holds the programs that compute the results (41 programs run by `code/replicate.sh`, and the modules they import), with their exact saved results (JSON files); `code/independent_checks/` holds 37 independent check programs written from the text alone, with their saved outputs; `code/figure_scripts/` draws Figures 1 and 6 to 9; `code/figures/` holds TikZ files written by the programs and three hand-drawn TikZ files read as data by two checks (not used by the paper; the paper uses the black-and-grey figures in `paper/`). `code/README_code.md` describes every program.

## Changes in version 1.1

The series footnote and the series paragraph list Papers IX, X and XI.

Version 1.0 remains available under the DOI https://doi.org/10.5281/zenodo.25435013.

## The question

Suppose an AI system recommends the better economic policy in 75 out of 100 cases, and governments follow its advice in 50. Has AI improved welfare? Surprisingly, these figures are consistent with both substantial gains and substantial losses: the answer depends on which recommendations are followed and on what happens after a refusal.

The paper studies the limits of AI in economic policymaking and when human judgment adds value. AI can build models and simulate outcomes, but simulation cannot reveal what the records leave out. In a synthetic model where transfers replace a reduced VAT rate, an adviser recommends, officials vote, an agency executes and a refusal can trigger a substitute payment. AI and human offices differ only in procedures and prices. The paper derives sharp bounds on what records reveal and the regret-minimizing choice of pilots and tests.

Several results are counterintuitive:

- Greater political acceptance of recommendations can lower the value of a pilot.
- A more accurate assessment shown to officials before they vote can worsen outcomes.
- Combining AI and human review need not beat the better office.
- Rewarding an adviser for political approval can lose the welfare optimum.
- Suspending a program after complaints can stop learning.

Exact examples show when to rely on AI, commission human analysis, combine both, experiment further or leave policy unchanged. Human judgment can help when field inquiry finds a cause missing from the records, not when it repeats the AI's evidence. All economies are synthetic and fully specified; every number is an example or a proof witness, not an estimate.

## Results and their status

Statements are numbered by type through the whole text (Theorems, Propositions and Corollaries have separate counters): Theorems 1 to 12 and Propositions 1 to 7 are in Sections 2 to 9, Theorems 28 to 32 and Proposition 11 in Sections 10 and 11, and Theorems 13 to 27, Propositions 8 to 10 and Corollary 1 in the appendices. "Computer-assisted" means that the proof is an exact finite computation that the text describes and the programs carry out.

1. **Theorems 1 and 2 (what accuracy and uptake identify).** The sharp set of offer effects compatible with an administrative record, when approval and execution are separate stages and refusal can trigger a substitute payment; the worst feasible welfare can occur at an interior execution rate, and a refusal threshold is sharp. *Proved; tested against a brute-force minimization and on 1,500 random releases.*
2. **Theorem 3 and Proposition 1 (what an audit must read).** An exact condition for audit readings to sign welfare; at a welfare tie an adaptive audit must pay for a sufficient set of readings; the value of one audit. *Proved; the design table of Section 3.5 is computed by an exact enumeration of all 128 subsets of readings.*
3. **Theorem 4 (reversals).** One public assessment bit can reverse the ranking of direct submission and public review 2n - 1 times as the prior rises from .75 to 1. *Proved; the construction checked exactly for n = 1 to 10; the converse holds for the stated structure only.*
4. **Theorem 5 and Propositions 2 to 4 (learning).** Over a finite horizon, minimax-regret experimentation is the value of a finite game over contingent plans, attained by an explicit lottery. *Proved; Theorem 5 applies the plans of Smallwood and Sondik (1973) and the duality of Kleine Buening et al. (2023).*
5. **Theorems 6 to 11, Proposition 5 (approval, fees and offices in the dynamic example).** Higher political approval can lower the value of a pilot and change the best first test; the exact fee and delivery boundary; a joint AI and human office gains only when a contingent use of both procedures beats the better one, and the gain is small and removed by a small fee. *Theorem 8 proved; the others computer-assisted, for one synthetic two-economy example.*
6. **Theorem 12 and Propositions 6, 7 (training objectives).** Mixing welfare with an approval reward loses the welfare optimum beyond an explicit weight; refusal labels identify a cell only under stated conditions. *Proved; Theorem 12 is an elementary property of linear scalarization; Proposition 6 is the prevalence correction of Rogan and Gladen (1978) applied to the refused cohort.*
7. **Theorems 13, 14, Proposition 8, Corollary 1 (Appendices A and B).** The minimum size of a refusal-only binomial test, a finite operational test, a pooled audit, and the reduction of a continuum of commitments. *Proved.*
8. **Theorems 15 to 17 (Appendix C).** Common margins and drift, the boundary for abstention, and reversals under conditional independence. *Theorems 15 and 16 computer-assisted; Theorem 17 proved.*
9. **Theorems 18 to 23 (decisions with missing evidence, Section 8 and Appendix D).** *Theorems 18 to 21 and 23 proved. Theorem 22 (price of discretion) computer-assisted: its lower bounds are exact values of finite games; its upper bounds and the fee claim for every eta in [0, .05] rest on a Bernstein certificate computed by the programs, which the separate reading tested in floating point but did not rebuild.*
10. **Theorems 24 to 27, Propositions 9 and 10 (who discovers a failing assumption, Section 9 and Appendix E).** *Theorems 24 to 27 computer-assisted, for the stated benchmark; Propositions 9 and 10 proved.*
11. **Theorems 28, 29 and Proposition 11 (renewal, Section 10).** When selective suspension stops learning, and the price of independent follow-up. *Proved with standard Markov-chain arguments.*
12. **Theorems 30 to 32 (one transfer reform, three decisions, Section 11).** The value of access to field investigation, the price of a restricted release and the private choice of one question. *Computer-assisted for the benchmark of Section 11; the general parts of Theorems 31 and 32 are proved.*

Section 12 of the paper lists every statement with how it was checked.

## What is known and is used as such

Partial identification of program effects with missing outcomes, imperfect compliance and substitutes (Manski 2003; Horowitz and Manski 2000; Balke and Pearl 1997; Kline and Walters 2016; Kamat 2024); linear-programming identification (Molinari 2008; Han 2024; Paper III); least-favorable testing (Huber and Strassen 1973; Lehmann and Romano 2005); finite-horizon plans and minimax-Bayes duality (Smallwood and Sondik 1973; Kleine Buening et al. 2023); the regret criterion (Savage 1951; Manski 2004) and regret balancing (Wang and Boutilier 2003); the prevalence correction (Rogan and Gladen 1978); linear scalarization (Roijers, Whiteson and Oliehoek 2015); the value of subgroup choice (Espinoza et al. 2014); the dynamic comparison of experiments (a result of Greenshtein, as stated in de Oliveira 2018); the delay threshold of Appendix F (Levin and May 1976; Kuruklis 1994). Section 12 of the paper gives the comparisons and the works known to us only through their abstracts or records.

## Limits

All economies are synthetic; the numbers are examples, not estimates, and say nothing about magnitudes in an actual reform. Theorem 1 is sharp only under its own restrictions (no released link between flags and outcomes, reporting arbitrary in type, a fixed statutory fallback, an implementable binary signal). The dynamic results are for one two-economy example with fixed response tables; the office comparisons hold the preferences of officials and the response laws fixed, and the gains of the joint office are small (at most .0077 normalized units, one normalized unit being .05 original units). Theorem 22 holds for the listed parameter values and rests on a computed certificate. Sections 9 to 11 rest on stipulated prices, response models and benchmark parameters; their thresholds are specific to these inputs. Regret and floor criteria give different answers, and each figure is stated with its criterion. The purchase probability .5245 of Theorem 32 assumes that the adverse law is fixed before the ministry's private draw.

## How to check

From the repository root, with Python 3.10 or later:

    sh code/replicate.sh
    sh code/independent_checks/run_all.sh

The first command reruns the 41 programs of `code/replication/` in turn (Python standard library only, exact rational arithmetic, about eleven minutes); each stops with a failed assertion if a check fails, and every saved result is reproduced exactly. Keep assertions enabled (never `-O`). The second runs the 37 independent check programs (they need numpy, scipy and sympy; about 35 minutes); each prints its comparisons, ends with `RESULT: PASS` and writes its output to the `outputs/` folder of its group. The figure scripts need matplotlib. `code/README_code.md` lists each program, what it checks and its run time. `bash build.sh` typesets the paper in a new folder. `MANIFEST.sha256` lists the SHA-256 of every file (text files read with LF line ends).

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs and the first version of the text were obtained with Astra; separate checks, made with Claude Fable 5.2, went through the proofs, recomputed the printed numbers, in exact arithmetic where possible, and compared the cited results with their sources, and led to corrections (the description of Theorem 4 in the introduction now says that it varies the prior; the closed form of Proposition 1 is stated for symmetric returns under the ledger (2); a claim of Section 6.1 was restricted to equal priors; the four floors of Section 11.3 are now called floors of regret solutions and the maximin floors are given beside them; the converse of Theorem 4, the condition on the political cost in Section 2.3 and the role of ties in Theorem 18 were made explicit; the results that rest on exact finite computation are marked as computer-assisted where they are stated; the ten plan lines behind Theorems 31 and 32 are printed in Appendix F.6; the description of the computations was replaced by what the programs of the repository check, and counts that no program of ours produces were dropped; a sentence of Section 9.2 that the model does not use was removed; and credits to earlier work were added and descriptions of several cited works were corrected). The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments in separate readings and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the paper.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Text, figures and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Limits of AI and the Value of Human Judgment in Economic Policy.* Version 1.1, 23 December 2026. https://doi.org/10.5281/zenodo.25435012 (all versions); https://github.com/tatashbar/limits-of-ai-and-the-value-of-human-judgment. See `CITATION.cff`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
