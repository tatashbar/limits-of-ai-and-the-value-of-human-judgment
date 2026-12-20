"""Exact model of Appendix C (local regimes per date, joint law over strings z=(z1,z2,zT)), written
independently from the text. Uses the pilot laws of model5. Masses are unnormalized joint probabilities."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from model5 import F, D, AUDIT, DIAG, pilot

STR = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]


class Joint:
    def __init__(self, office, r=F(4, 5)):
        procs = []
        if office in ('A', 'AH'):
            procs.append(('P', {}))
        if office in ('H', 'AH'):
            procs.append(('Q', {'proc': 'public', 'r': r}))
        self.pil = {n: pilot(**kw) for n, kw in procs}
        self.tests = {'Da': AUDIT, 'L': DIAG}

    def outcomes(self, a, i, pend):
        """list of (key, f(z)->likelihood, capacity factor, newpend); reward function of z"""
        if pend is None:
            due = [('-', lambda z: F(1), F(1))]
        else:
            law, bi = pend
            due = [(dk, (lambda z, p=p, bi=bi: p[z[bi]]), f) for dk, p, f in law]
        if a == 'W':
            base = [(('w',), lambda z: F(1), F(1), None)]
            rew = lambda z: F(0)
        elif a in self.tests:
            pp, fee = self.tests[a]
            base = [(('+',), lambda z, pp=pp: pp[z[i]], F(1), None), (('-',), lambda z, pp=pp: 1 - pp[z[i]], F(1), None)]
            rew = lambda z, fee=fee: -fee
        else:
            rw, obs = self.pil[a]
            base = [(key, (lambda z, p=o['p']: p[z[i]]), o['t'], (o['due'], i) if o['due'] is not None else None) for key, o in obs.items()]
            rew = lambda z, rw=rw: rw[z[i]]
        out = []
        for key, lf, t, newp in base:
            for dk, df, fct in due:
                out.append(((key, dk), (lambda z, lf=lf, df=df: lf(z) * df(z)), t * fct, newp))
        return out, rew

    def actions(self, i, j, pend):
        if i > 1:
            return []
        acts = ['Da', 'L']
        if j:
            acts += list(self.pil)
        if pend is not None:
            acts.append('W')
        return acts

    def best(self, w, i=0, k=F(1), j=1, pend=None):
        """optimal (value, plan) for masses w (dict z->mass); i = 0,1 evidence dates; i=2 stop only"""
        s = sum(m * (2 * z[2] - 1) for z, m in w.items())
        opts = [(k * s, 'R'), (-k * s, 'F'), (F(0), 'O')]
        bestv, bestp = max(opts, key=lambda x: x[0])
        if sum(w.values()) == 0:
            return F(0), 'O'
        for a in self.actions(i, j, pend):
            outs, rew = self.outcomes(a, i, pend)
            v = sum(m * rew(z) for z, m in w.items())
            kids = {}
            for key, lf, fct, newp in outs:
                w2 = {z: m * lf(z) for z, m in w.items()}
                if sum(w2.values()) == 0:
                    kids[key] = 'O'
                    continue
                cv, cp = self.best(w2, i + 1, k * D * fct, j - (1 if a in self.pil else 0), newp)
                v += cv
                kids[key] = cp
            if v > bestv:
                bestv, bestp = v, (a, kids)
        return bestv, bestp

    def evaluate(self, plan, z, i=0, k=F(1), j=1, pend=None, mass=F(1)):
        """expected return of a plan under the point mass z (mass carried along)"""
        if mass == 0:
            return F(0)
        if isinstance(plan, str):
            sgn = {'R': 1, 'F': -1, 'O': 0}[plan]
            return mass * k * sgn * (2 * z[2] - 1)
        a, kids = plan
        outs, rew = self.outcomes(a, i, pend)
        v = mass * rew(z)
        for key, lf, fct, newp in outs:
            m2 = mass * lf(z)
            if m2 == 0:
                continue
            v += self.evaluate(kids[key], z, i + 1, k * D * fct, j - (1 if a in self.pil else 0), newp, m2)
        return v

    def coeffs(self, plan):
        return {z: self.evaluate(plan, z) for z in STR}


def law_value(coef, P):
    return sum(P.get(z, 0) * coef[z] for z in STR)
