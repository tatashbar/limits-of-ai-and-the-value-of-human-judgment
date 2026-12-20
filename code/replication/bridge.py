"""Cross-check Paper VIII outputs and derive the prior regions at review accuracy 4/5.

Uses only the generated JSON files. Neither solver is imported. Quantities are
exact and pairs are in the order (minus, plus). Run after the three generators.
"""
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HALF = Q(1, 2)
OFFICES = ("A", "H", "AH")


def read(section, name):
    return json.loads((ROOT / f"m{section}" / "results" / f"{name}.json").read_text())


def numbers(xs):
    return list(map(Q, xs))


def expect(pair, p=HALF):
    x, y = numbers(pair)
    return (1-p)*x + p*y


def history(cfg):
    pair, data = read(1, "paired"), read(1, "comparisons")
    ledger, logs = read(2, "ledger"), read(3, "historical")
    paths = {r["path"]: r for r in read(1, "subsidy")}
    for item in ledger["paths"]:
        src = paths[item["path"]]
        eligible, other = item["paid"]
        incidence = [eligible-2, other-2, 4-eligible-other]
        assert item["incidence"] == incidence == [src[k] for k in ("poor", "others", "treasury")]
        assert item["W"] == src["welfare"] == eligible-2
        assert Q(item["exclusion"]) == Q(src["exclusion"]) == 1-Q(eligible, 3)
    unit = Q(".05")
    obs = []
    for i, key in enumerate(("low", "high")):
        row, second, third = pair[key], ledger["worlds"][i], logs[i]
        assert third["economy"] == "-+"[i]
        assert [[100*Q(x) for x in line] for line in row["rows"]] == second["table"] == third["counts"]
        (x, failed1, harm), (bad, failed0, success) = map(numbers, row["rows"])
        refusal = harm+success
        w = x+failed1
        approval = w+bad+failed0
        q = w+harm
        assert (approval, refusal, x+bad, x, q) == tuple(numbers([".6", ".4", ".4", ".3", ".7"]))
        assert (w, harm, q, x, x+bad) == tuple(Q(row[k]) for k in ("w", "r", "q", "x", "a"))
        assert w/approval == Q(second["approved_posterior"]) >= Q(".75")
        assert harm/refusal == Q(second["refusal_posterior"]) <= Q(".65")
        # Net return when the registry proposal fails over to assisted payment.
        gross = sum(amt*paths[t]["welfare"] for amt, t in
                    zip([x, bad, harm, success], ["R1", "R0", "F1", "F0"]))
        net = gross-unit
        assert net == Q(row["W"]) == Q(".45")-2*harm == Q(pair["W"][i])
        assert net/unit == Q(second["R"]) == Q(third["R"])
        # An assisted filing is a different, previously unsupported proposal.
        assisted = (1-q)*(HALF if i == 0 else Q(1, 6))-Q(".10")
        assert assisted/unit == Q(second["F"]) == Q(third["F"]) == -net/unit
        prob = success/refusal
        assert prob == Q(third["positive_audit"]) == Q(data["prob_good_F"][i])
        obs.append(dict(counts=second["table"], harm=harm, R=net, F=assisted, audit_positive=prob))

    # The enriched file pins down the entire line segment, with w = q-harm.
    lower = max(0, q-(approval-bad))
    upper = min(refusal*Q(".65"), q-max(Q(".75")*approval, x))
    intercept = x-2*bad+refusal-unit
    assert [lower, upper] == [obs[1]["harm"], obs[0]["harm"]] == [Q(".20"), Q(".25")]
    assert intercept == Q(".45")
    assert lower < intercept/2 < upper and intercept/(2*refusal) == Q(9, 16)

    yes = [item["audit_positive"] for item in obs]
    post = [z[1]/sum(z) for z in [yes, [1-v for v in yes]]]
    assert post == numbers(data["posterior_plus"]) and post[0] > HALF > post[1]
    # Fixed memo versus abstention, old fee, no clock loss.
    static = [r["R"]*r["audit_positive"]-Q(".002") for r in obs]
    assert static == numbers(data["one_audit"]) and expect(static) == Q(data["mean"])
    assert expect(static)+Q(".002") == Q(data["gross_mean"])
    # With assisted filing available, use R after +, F after -, pay for a date.
    fee, clock = Q(cfg["audit_fee"]), Q(cfg["clock"])
    dynamic = [clock*(r["audit_positive"]*r["R"]+(1-r["audit_positive"])*r["F"])/unit-fee
               for r in obs]
    assert expect(dynamic) == Q(".11")
    assert expect(dynamic) == Q(read(2, "variants")["one_date"]["solution"]["first_actions"]["A"])
    assert expect(dynamic) == Q(read(3, "comparisons")["one_date"]["A"]["first_actions"]["D"])
    return dict(original_per_normalized=unit, worlds_original=obs, feasible_harm=[lower, upper],
                W_intercept=intercept, W_slope=-2, harm_cutoff=intercept/2,
                harm_cutoff_given_refusal=intercept/(2*refusal), posteriors_on_plus=post,
                static_RO_original=dict(fee=Q(".002"), payoffs=static, value=expect(static)),
                dynamic_RF_normalized=dict(fee=fee, clock=clock, payoffs=dynamic, value=expect(dynamic)))


def pilot(kernel, base):
    # Reconcile direct submission with the plain arm of the reward comparison.
    field, news, due = kernel["pilot"]
    arm = read(3, "reward")["procedures"]["plain"]
    assert field == arm["field"]
    assert set(news) == set(kernel["paths"]) == {item[0] for item in arm["kernel"]}
    assert all(sum(Q(v[0][i]) for v in news.values()) == 1 for i in range(2))
    assert all(sum(Q(v[0][i]) for v in due.values()) == 1 for i in range(2))
    totals = []
    for code, probs, k, tails in arm["kernel"]:
        row = kernel["paths"][code]
        assert news[code] == [probs, k] and probs == row["likelihoods"] == arm[code]
        assert {s: [p, f] for s, p, f in tails} == (due if code == "U" else {})
        assert Q(row["posterior"]) == Q(probs[1])/(2*expect(probs))
        assert Q(row["capacity"]) == Q(k)*Q(kernel["config"]["clock"])
        sub = base["bayes"]["tree"]["P"][code]
        chosen = sub if isinstance(sub, str) else next(iter(sub))
        assert chosen == row["chosen"]
        assert Q(row["values"][chosen]) == max(numbers(row["values"].values()))
        totals.append(expect(probs)*Q(row["values"][chosen]))
    assert sum(totals) == Q(arm["continuation"])
    net = expect(field)+sum(totals)
    assert net == Q(arm["welfare"]) == Q(base["bayes_value"])
    return dict(direct_field=expect(field), continuation=sum(totals), value=net,
                immediate_codes=sorted(news), pending_codes=sorted(due))


def translate(x):
    """Canonicalize only the experiment names and the branch separators."""
    if isinstance(x, list):
        return [translate(v) for v in x]
    if isinstance(x, dict):
        return {translate(k): translate(v) for k, v in x.items()}
    if isinstance(x, str):
        if x in ("A", "H", "P"):
            return dict(A="D", H="L", P="plain")[x]
        if x.startswith(("a-", "a+", "h-", "h+", "wait/")):
            return dict(a="d", h="l", w="w")[x[0]]+x[1:].replace("/", ":")
    return x


def matched(cfg, base, comparisons):
    variants = read(2, "variants")
    assert variants["base"]["solution"] == base
    matches = {}
    for name, rec in comparisons.items():
        target = {**cfg, **rec["overrides"]}
        for key, ref in variants.items():
            if {**cfg, **ref["overrides"]} == target:
                assert name not in matches
                # Exact equality of all trees, breakpoints, state returns, Bayes
                # and first-action values, dual prior and minimax certificate.
                assert translate(ref["solution"]) == rec["A"], (name, key)
                matches[name] = dict(dynamic=key, pieces=len(rec["A"]["pieces"]))
    unique = {row["dynamic"] for row in matches.values()}
    count = sum(row["pieces"] for row in matches.values())
    assert len(matches) == 21 and len(unique) == 20 and count == 150
    return dict(rows=matches, distinct=len(unique), total_pieces=count)


def rebuild(cfg, data):
    """Scalar Bellman check on unnormalized masses, from the released kernels.

    This is limited to the base two-date experiment and the two submission
    rules. It can also evaluate a fixed tree, with no maximization.
    """
    assert cfg["horizon"] == cfg["budget"] == 2 and cfg["pilots"] == 1
    assert cfg["trust"] and Q(cfg["toll"]) == 0 and cfg["allow_review"] and cfg["allow_audit"]
    clock, accuracy = Q(cfg["clock"]), Q(cfg["review_accuracy"])
    raw = read(3, "reward")["procedures"]
    pilots = {m: (numbers(raw[m]["field"]), raw[m]["kernel"]) for m in ["plain", "public"]}
    actions = {}
    for code, yes, cost in [("D", [x["audit_positive"] for x in data["worlds_original"]], "audit_fee"),
                           ("L", [1-accuracy, accuracy], "review_fee")]:
        actions[code] = ([-Q(cfg[cost])]*2, [(code.lower()+"+", yes, 1, []),
                                            (code.lower()+"-", [1-u for u in yes], 1, [])])
    modes = {"A": ["plain"], "H": ["public"], "AH": ["plain", "public"]}

    def values(office, p, tree=None):
        def step(mass, dates, k, unused, due, fixed):
            delta = k*(mass[1]-mass[0])
            stop = {"F": -delta, "R": delta, "O": Q(0)}
            if isinstance(fixed, str):
                return {fixed: stop[fixed]}
            if dates == 0:
                assert fixed is None
                return stop
            # Two vouchers imply that any remaining date can fund a purchase.
            menu = dict(actions)
            if unused:
                menu.update({m: pilots[m] for m in modes[office]})
            if due:
                menu["W"] = ([0, 0], [("wait", [1, 1], 1, [])])
            results = {} if fixed is not None else stop
            for act in menu if fixed is None else fixed:
                field, obs = menu[act]
                total = sum(w*v for w, v in zip(mass, field))
                for key, probs, factor, tails in obs:
                    for tag, old, release in due or [("", [1, 1], 1)]:
                        nxt = [w*Q(v)*Q(u) for w, v, u in zip(mass, probs, old)]
                        if not sum(nxt):
                            continue
                        label = key+(":"+tag if tag else "")
                        subtree = None if fixed is None else fixed[act][label]
                        scale = k*clock*Q(factor)*Q(release)
                        scores = step(nxt, dates-1, scale, unused and act not in pilots, tails, subtree)
                        total += max(scores.values())
                results[act] = total
            return results

        return step([1-p, p], 2, Q(1), True, [], tree)
    return values


def prior_regions(offices, values):
    """Exact common partition, including any intersections of the standalones."""
    def V(m, p):
        return max(expect(row["payoffs"], p) for row in offices[m]["pieces"])

    cuts = set()
    rows = {}
    for m in OFFICES:
        solution = offices[m]
        rows[m] = solution["pieces"]
        left = Q(0)
        for row in rows[m]:
            lo, hi = numbers(row["interval"])
            assert lo == left < hi
            left = hi
            cuts.update([lo, hi])
            # A fixed feasible tree supports the entire claimed line.
            assert [max(values(m, p, row["tree"]).values()) for p in (0, 1)] == numbers(row["payoffs"])
            for p in (lo, hi):
                assert expect(row["payoffs"], p) == V(m, p)
        assert left == 1
        actions = values(m, HALF)
        assert actions == {k: Q(v) for k, v in solution["first_actions"].items()}
        assert max(actions.values()) == V(m, HALF) == Q(solution["bayes_value"])

    def difference(p):
        return V("H", p)-V("A", p)

    nodes = set(cuts)
    for x, y in zip(sorted(cuts), sorted(cuts)[1:]):
        a, b = difference(x), difference(y)
        if a*b < 0:
            nodes.add(x+(y-x)*a/(a-b))
    cross = Q(747386750, 1496004067)
    assert nodes-cuts == {cross} and len(nodes) == 24
    assert [len(rows[m]) for m in OFFICES] == [10, 11, 12]
    left = Q(6318720, 23277553)
    joint = Q(219876545, 509262597)
    right = Q(178303605, 355535953)
    pivot = Q(133, 288)
    peak = Q(8614147, 18402632)
    assert {left, joint, right, pivot, peak} <= nodes

    def record(p):
        a, h, j = [V(m, p) for m in OFFICES]
        assert j >= max(a, h)
        assert (j > a) == (left < p < right)
        assert (j > max(a, h)) == (joint < p < right)
        return dict(p=p, A=a, H=h, AH=j, review=j-a, joint=j-max(a, h))

    table = []
    ordered = sorted(nodes)
    for p in ordered:
        row = record(p)
        # Maxima of affine plans are convex. An independent maximum at
        # both ends and one feasible plan attaining both certify each interval.
        for m in OFFICES:
            assert max(values(m, p).values()) == row[m]
        table.append(row)
    for x, y in zip(ordered, ordered[1:]):
        mid = record((x+y)/2)
        assert difference(x)*difference(y) >= 0
        for m in OFFICES:
            assert any(expect(z["payoffs"], x) == V(m, x) and
                       expect(z["payoffs"], y) == V(m, y) for z in rows[m])
        if mid["joint"] > 0:
            line = next(z for z in rows["AH"] if Q(z["interval"][0]) < mid["p"] < Q(z["interval"][1]))
            branches = line["tree"]["L"]
            assert set(branches["l+"]) == {"plain"} and set(branches["l-"]) == {"public"}
            assert branches["l+"]["plain"]["B"] == ("F" if mid["p"] < pivot else "R")
    plans = [z["tree"]["L"] for z in rows["AH"] if z["interval"][0] in (str(joint), str(pivot))]
    assert len(plans) == 2
    assert plans[0]["l-"] == plans[1]["l-"]
    assert {k for k in plans[0]["l+"]["plain"]
            if plans[0]["l+"]["plain"][k] != plans[1]["l+"]["plain"][k]} == {"B"}

    maxima = {}
    for col in ("joint", "review"):
        best = max(z[col] for z in table)
        (at,) = [z["p"] for z in table if z[col] == best]
        maxima[col] = dict(p=at, value=best)
    assert maxima["joint"] == dict(p=peak, value=Q(444615608777463, 57508225000000000))
    assert Q(offices["H"]["minimax"]["least_favorable"]) == peak
    assert Q(offices["AH"]["minimax"]["least_favorable"]) == right
    for m in OFFICES:
        cert = offices[m]["minimax"]
        regret = max(1-z[m] for z in table)
        assert regret == Q(cert["regret"])
        assert regret == 1-V(m, Q(cert["least_favorable"]))
        w = Q(cert["weight_left"])
        for i in (0, 1):
            assert w*Q(cert["left"]["payoffs"][i])+(1-w)*Q(cert["right"]["payoffs"][i]) == 1-regret
    return dict(accuracy=Q(".8"), surcharge=0, pieces={m: len(rows[m]) for m in OFFICES},
                strict_review_open=[left, right], strict_joint_open=[joint, right],
                B_switch=pivot, standalone_cross=cross, maxima=maxima, nodes=table, equal_prior=record(HALF))


def main():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    kernel, direct = read(2, "kernel"), read(2, "base")
    cfg = kernel["config"]
    comparisons = read(3, "comparisons")
    data = history(cfg)
    links = dict(history=data, pilot=pilot(kernel, direct),
                 direct_matches=matched(cfg, direct, comparisons),
                 prior_regions=prior_regions(comparisons["base"], rebuild(cfg, data)))
    (ROOT / "linked.json").write_text(json.dumps(links, default=str, sort_keys=True, indent=2)+"\n")
    print("PASS  historical pair, payment ledger, audit prices and direct pilot kernels")
    print("PASS  21 matching scenario rows, 20 distinct specifications, 150 direct policy pieces")
    print("PASS  33 fixed plans, 24 exact prior nodes, 3 regret certificates and both strict regions")


if __name__ == "__main__":
    main()
