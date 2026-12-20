"""Exact incidence of a contingent rule in the L,P,T regime model.

All monetary amounts are in dynamic units per original rollout population.
Coverage and execution are unconditional population shares. Pilot shares use
the separate 1% pilot population.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache

import choice

ONE = Q(1)
DECAY = Q(24, 25)
PILOTS = ('plain', 'public')


def _exposures(tree, P):
    """Weight pilot launches before their vote and national filings by capacity."""
    reached = defaultdict(Q)

    def buy(a, z, date, prob):
        if a in PILOTS:
            reached[a, z[1]] += prob
        else:
            reached[a] += prob
        return choice.events(a, z, date)[1]

    def finish(z, act, prob, date, factor):
        assert act in choice.stop and 0 <= factor <= 1
        live = prob * DECAY**date
        reached['expiration'] += prob - live
        reached['holdback'] += live * (1 - factor)
        reached[act, z[2]] += live * factor

    for z, w in choice.tape(P).items():
        if isinstance(tree, str):
            finish(z, tree, w, 0, ONE)
            continue
        (a, first), = tree.items()
        assert a in ('D', 'L') + PILOTS
        for obs, late, p, now, resolved in buy(a, z, 0, w):
            if not p:
                continue
            node = first[obs]
            if isinstance(node, str):
                finish(z, node, w*p, 1, now)
                continue
            (b, rule), = node.items()
            assert b in ('D', 'L') or (b == 'W' and late) or (b in PILOTS and a not in PILOTS)
            for label, _, q, change, _ in buy(b, z, 1, w*p):
                if q:
                    key = label + (':' + late if late else '')
                    finish(z, rule[key], w*p*q, 2, resolved*change)
    return reached


@lru_cache(None)
def _pilot(mode, bit):
    """Joint masses per launch. Include deliveries whose receipts never arrive."""
    flow, atoms = choice.events(mode, (0, bit, 0, 0, 0), 0)
    mass = defaultdict(Q)
    for label, _, p, _, _ in atoms:
        mass[label.split('/')[0]] += p
    # The maintained model verifies .80 or .40 and delays half. Undo that
    # thinning within the known kernel, including paid but unobserved cases.
    good, bad = mass['G'] / Q('.40'), mass['B'] / Q('.20')
    assert good + bad == mass['G'] + mass['B'] + mass['U']
    assert (good - 2*bad)/5 - Q('.08') == flow
    return good, bad, mass['X'], mass['M'], mass['N']


def _groups(r1, r0, f1, f0, scale):
    """Apply the four settlement rows to masses of R and F by cohort match."""
    adopted = r1 + r0 + f1 + f0
    eligible_paid = 3*r1 + f1 + 3*f0
    other_paid = r0 + f1
    return dict(adoption=adopted, coverage=eligible_paid/3,
                missing=1-eligible_paid/3, excluded=adopted-eligible_paid/3,
                persistence=1-adopted, eligible=scale*(eligible_paid-2*adopted),
                other=scale*(other_paid-2*adopted),
                treasury_gross=scale*(4*adopted-eligible_paid-other_paid))


def ledger(tree, P, fee=0):
    """Evaluate one deterministic tree at one law. fee is a fixed office cost."""
    x = _exposures(tree, P)
    R = x['R', 0] + x['R', 1]
    F = x['F', 0] + x['F', 1]
    O = x['O', 0] + x['O', 1]
    harmful = Q('.25')*x['R', 0] + Q('.20')*x['R', 1]
    direct = Q('.15')*x['F', 0] + Q('.05')*x['F', 1]
    fallback = Q('.40')*R
    row = _groups(Q('.30')*R, Q('.10')*R, harmful, fallback-harmful+direct, Q(20))
    row.update(R_filed=R, R_approved=Q('.60')*R, R_executed=Q('.40')*R,
               R_failed=Q('.20')*R, F_filed=F, F_approved=direct,
               F_direct=direct, F_fallback=fallback, F_executed=direct+fallback,
               F_refused=F-direct, abstention=O, expiration=x['expiration'],
               holdback=x['holdback'], capacity=R+F+O, filing_fees=R+2*F)
    assert row['persistence'] == O + row['R_failed'] + row['F_refused'] + x['expiration'] + x['holdback']
    assert row['adoption'] == row['R_executed'] + row['F_executed']

    launches = [(x[a, i], _pilot(a, i)) for a in PILOTS for i in (0, 1)]
    tried = sum(w for w, _ in launches)
    g, b, failed, amended, refused = (sum(w*v[j] for w, v in launches) for j in range(5))
    trial = _groups(g, b, Q(0), Q(0), Q(1, 5))
    trial.update(offered=tried, approved=g+b+failed, executed=g+b, failed=failed,
                 amended=amended, refused=refused, fees=Q('.08')*tried)
    assert tried == trial['approved'] + amended + refused <= 1
    assert trial['executed'] == Q('.75')*trial['approved']
    for part, fees in ((row, row['filing_fees']), (trial, trial['fees'])):
        part['treasury'] = part['treasury_gross'] - fees
        part['net'] = 2*part['eligible'] + part['other'] + part['treasury']
        assert part['eligible'] + part['other'] + part['treasury'] == -fees
        assert part['missing'] == part['persistence'] + part['excluded']
        assert 0 <= part['coverage'] <= part['adoption'] <= 1

    # Keep national incidence and pilot incidence separate. Aggregate the
    # monetary columns with testing and office charges exactly once.
    for name in ('eligible', 'other', 'treasury_gross', 'treasury', 'net'):
        row['national_' + name] = row[name]
        row[name] += trial[name]
    row.update(('pilot_' + k, v) for k, v in trial.items())
    row.update(audit_fees=Q('.01')*x['D'], diagnostic_fees=Q('.05')*x['L'],
               office_fee=Q(fee))
    extra = row['audit_fees'] + row['diagnostic_fees'] + row['office_fee']
    row['fees'] = row['filing_fees'] + row['pilot_fees'] + extra
    row['treasury'] -= extra
    row['net'] -= extra
    assert row['net'] == 2*row['eligible'] + row['other'] + row['treasury']
    assert row['treasury'] == row['treasury_gross'] - row['fees']
    assert row['net'] == row['eligible'] - row['fees']
    return row


def rule_ledger(result, P):
    """Average complete rows under the initial lottery returned by choice.solve."""
    rows = [(w, ledger(tree, P, result['fee'] if j == 'AH' else 0))
            for w, j, tree in result['plans']]
    assert sum(w for w, _ in rows) == 1
    out = {k: sum(w*row[k] for w, row in rows) for k in rows[0][1]}
    assert out['net'] == choice.dot(choice.tape(P), result['vector'])
    return out


def check():
    """Reconcile with the signed payoff vector, including interior laws and fees."""
    laws = choice.base(0) + choice.base(Q(1, 8)) + choice.base(1)
    laws += [choice.population({z: Q(7 if z[i] == z[2] else 1, 32) for z in choice.Z})
             for i in (0, 1)]
    ends = [choice.population({z: ONE}) for z in [(0, 0, 0), (1, 1, 1)]]
    for i, P in enumerate(ends):
        r, f = ledger('R', P), ledger('F', P)
        assert r['coverage'] == (Q(8, 15), Q(17, 30))[i]
        assert f['coverage'] == (Q('.15'), Q('.05'))[i]
        assert r['persistence'] == Q('.20') and f['excluded'] == 0
        assert r['other'] == (-25, -26)[i] and f['other'] == (-6, -2)[i]
        assert ledger('O', P, Q('.07'))['treasury'] == -Q('.07')

    trees = ['R', 'F', 'O']
    # Exercise each feasible pair of purchases. Test waiting only with a
    # pending item, and use R, F and O at different terminal observations.
    for a, (_, first) in choice.expand().items():
        for b in ('D', 'L', 'plain', 'public', 'W'):
            children = {}
            for key, (_, options) in first.items():
                if b in options:
                    leaves = options[b][1]
                    children[key] = {b: {o: 'RFO'[i % 3] for i, o in enumerate(sorted(leaves))}}
                else:
                    children[key] = 'O'
            if any(isinstance(v, dict) for v in children.values()):
                trees.append({a: children})
    for j in choice.rights:
        sol = choice.solve(ends, (j,), fee=Q('.003'))
        for P in ends + laws[-2:]:
            rule_ledger(sol, P)
        for _, _, tr in sol['plans']:
            if tr not in trees:
                trees.append(tr)
    for tree in trees:
        v = choice.vector(tree)
        for P in laws:
            row = ledger(tree, P, Q('.007'))
            assert all(isinstance(x, Q) for x in row.values())
            assert row['net'] + row['office_fee'] == choice.dot(choice.tape(P), v)
    print('PASS incidence:', len(trees), 'plans x', len(laws), 'laws and three office lotteries')


if __name__ == '__main__':
    check()
