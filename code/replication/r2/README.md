# Section 8 and Appendix D: decisions under incomplete evidence

All examples are synthetic. One unit of welfare or fees equals 0.05 original units per rollout population. Rates are fractions. Use Python 3.10 or later with the standard library and assertions enabled. Run the commands from the top folder of the code.

## Rebuild and inspect

```sh
sh replicate.sh
```

This regenerates the inherited inputs and the balanced table, fee diagram and three JSON files in `replication/r2/results/`. To rerun this step alone with the distributed inputs, use

```sh
set -e
for check in broadcheck independent incidence generate sensitivity archive table
do
    python3 -B "replication/r2/$check.py"
done
```

| File or check | What to look for |
| --- | --- |
| `broadcheck.py` | Prints the sharp filing bounds and the coverage thresholds for optional local validation in the broad family. It checks both ends of each interval using the affine inequalities in the proof. |
| `independent.py` | Reads the original pilot records and strategies in `replication/m3/results/`. Recomputes history values and checks the original pair, an interior reversal and the limits of a vertex calculation. |
| `incidence.py` | Checks group accounts against the policy payoffs, including failed attempts, lost reports and setup charges. |
| `certificates.json` | `generate.py` writes `reversal`, `balanced` and `profiles`. Each profile is indexed by the local radius at zero archive displacement. It contains fixed offices, the break-even price, office lotteries and matching adverse distributions at the fee breakpoints. |
| `sensitivity.json` | `sensitivity.py` writes `strip` with 20 adjacent closed intervals, `controls` with benchmark values and `transport` with checks on the two adverse archive laws. Each strip margin uses the larger family's joint policy and the smaller family's standalone lower bounds. |
| `archive.json` | `archive.py` writes a bracket for the retest cutoff and exact solutions at selected archive displacements for local radii of at least one half. |

## Change a parameter

```sh
python3 -B replication/r2/bounds.py --office AH --low 1/2 --high 1/2
python3 -B replication/r2/bounds.py --office mix --local 1/8 --archive 1/16 --pieces 2 --fee 1/250
python3 -B replication/r2/archive.py 1/10
```

These commands print JSON. The first fixes the archive at its midpoint and yields equal regret bounds of 0.25340451872. The second permits an office lottery and returns conservative bounds. The third uses the sharper archive formula with free offices and the full historical range. Pass rational numbers as fractions or decimals.

| Option in `bounds.py` | Meaning and default |
| --- | --- |
| `--office` | `A` allows a plain pilot, `H` a public pilot and `AH` either procedure. The default is `AH`. Select `mix` for all offices or `standalones` for a lottery over A and H. Nature fixes the law before the draw. |
| `--within` | Changes the informed comparator from the best of all three offices to the selected fixed office. |
| `--fee` | Fixed charge for AH in [0,1], default 0. It applies whenever AH is drawn, including immediate abstention. |
| `--local` | Radius η in [0,1], default 0. Each local regime's plus probability may differ from the terminal plus probability by at most η. The scripts often call this radius `d`. Pilot delivery stays at 0.75. |
| `--archive` | Displacement λ in [0,1], default 0. The terminal plus probability may differ from the archive index `t` by at most λ. |
| `--low`, `--high` | Closed band for `t` inside [0,1], default [0,1]. The historical harmful mass is 0.25 − 0.05t and each archive draw succeeds with probability (3 + t)/8. |
| `--pieces` | Positive integer, default 1. The guaranteed gap is at most `3 × (high − low) / (8 × pieces)`. Doubling the count halves the bound and can substantially increase runtime. |

## Read a certificate

* Exact fractions are strings. Use `fractions.Fraction` to parse them. A law contains `t` and a distribution `p` over three-bit strings in diagnostic, pilot, terminal order. Omitted strings have zero mass. A 1 selects the plus regime. The diagnostic and pilot bits apply whenever those services are used, including date two. Archive draws have a separate historical source.
* A `plans` entry lists probability, office and contingent tree. A leaf is `O` (retain VAT concession), `R` (registry filing) or `F` (direct assisted filing). Otherwise read the action, observe its record and follow the corresponding child. `D` draws an archive refusal and `L` buys a diagnostic. Their records are `d+`, `d-`, `l+` and `l-`.
* A `plain` or `public` pilot returns `M` (amended), `N` (refused), `X` (approved but failed), `G` or `B` (verified good or bad) or `U` (paid, unresolved). Public labels append `/0` or `/1` for the assessment. After `U`, a further date appends `:g`, `:b` or `:u` for a good, bad or lost report. Only then is the late outcome observed. `W` waits, as in `wait:g`.
* `adverse` or `adversary` gives weighted laws establishing a lower bound on regret. Each lottery line has regret `intercept + slope × fee` and net floor `base_floor − slope × fee`, where `slope` is the AH probability. Use the lowest regret line. The archive-only lottery omits the office field because every office can run it.
* `floor` and `policy_welfare_floor` enclose the least expected net welfare of the reported policy relative to retention. A negative floor is possible. The `incidence` rows include the two endpoint laws and the equal mixture of 001 and 110 within a single law.

## Scope of the numerical proof

`choice.py` uses voting primitives in `check_coupled8.py` and the exact simplex in `drift.py`. It solves a **finite** game by adding best responses. It constructs both possible archive readings inside each law before averaging across laws. Pooling archive success rates first can change the likelihood of two successes. Running this solver on vertices alone can miss interior welfare losses.

`certify.py` checks the reported zero-displacement policies throughout the feasible set by bounding cubic polynomials along chords. It encloses minima within 10⁻¹² dynamic units. For general radii, `bounds.py` solves a finite game on the vertices of each archive band and adds the proved uniform error. The conditional voting and reporting laws remain fixed. Changing those laws, allowing new commitments or using a different horizon requires a new proof.
