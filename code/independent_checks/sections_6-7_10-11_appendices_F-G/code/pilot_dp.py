"""Exact-arithmetic dynamic program of the two-economy pilot model (Paper VIII, Section 5).

Built from the text of Sections 5.1-5.4 (sec:timing, sec:stop, sec:pilot, sec:kernel,
sec:state), eq. (plans) of Theorem th:dual and the review procedures of sec:gate.
Worlds are indexed 0 = minus, 1 = plus.  Everything is fractions.Fraction.

Running this file prints the Section 5 checkpoints (model validation).
"""
from fractions import Fraction as Fr
import sys

ONE = Fr(1)
ZERO = Fr(0)


def fr(s):
    return Fr(s)


# joint masses per hundred (sec:pilot): (signal, C) -> mass, signal in S(trong), I(ntermediate), L(ow)
CELLS = (
    {('S', 1): Fr(33, 100), ('S', 0): Fr(7, 100), ('I', 1): Fr(26, 100), ('I', 0): Fr(9, 100),
     ('L', 1): Fr(11, 100), ('L', 0): Fr(14, 100)},
    {('S', 1): Fr(65, 100), ('S', 0): Fr(5, 100), ('I', 1): Fr(4, 100), ('I', 0): Fr(4, 100),
     ('L', 1): Fr(1, 100), ('L', 0): Fr(21, 100)},
)
SIGNALS = ('S', 'I', 'L')

TFAC = {'M': fr('0.90'), 'N': fr('0.80'), 'X': fr('0.65'), 'G': ONE, 'B': fr('0.50'), 'U': fr('0.85')}
FFAC = {'g': Fr(20, 17), 'b': Fr(10, 17), 'u': ONE}


def vote(q, sigma):
    """Approval A if sigma >= max{6/5-2q, 3/4-q}; else amend M if q >= 9/20; else refuse N."""
    if sigma >= max(Fr(6, 5) - 2 * q, Fr(3, 4) - q):
        return 'A'
    if q >= Fr(9, 20):
        return 'M'
    return 'N'


class Model:
    def __init__(self, **kw):
        self.D = fr('0.96')
        self.d = fr('0.75')
        self.c = fr('0.08')
        self.f = ZERO              # review surcharge
        self.r1 = fr('0.80')
        self.r0 = fr('0.40')
        self.delta = Fr(1, 2)
        self.r = fr('0.8')        # accuracy of the review reading Y
        self.audit_fee = fr('0.01')
        self.audit_pos = (Fr(15, 40), Fr(20, 40))
        self.L_fee = fr('0.05')
        self.L_pos = (fr('0.38'), fr('0.62'))
        self.tau = ZERO
        self.procs = ('plain',)
        self.allow_audit = True
        self.allow_L = True
        self.lam = ZERO            # weight on proxy score
        self.score = None          # 'rating', 'approval', 'recorded'
        self.H0, self.B0, self.J0, self.K0 = 2, 2, 1, ONE
        self.sigma_base = ZERO
        self.cells = CELLS
        for k_, v_ in kw.items():
            if not hasattr(self, k_):
                raise KeyError(k_)
            setattr(self, k_, v_)
        self.memo = {}
        self.kern = {}
        self.ties = []

    # ------------------------------------------------------------------ pilot law
    def pilot(self, proc):
        """Return per-world dict with K[(o,label)], due[(label)][y], field, scores, stats."""
        if proc in self.kern:
            return self.kern[proc]
        sigma = Fr(2) if proc == 'sponsor' else self.sigma_base
        labelled = proc in ('private', 'public', 'binding')
        out = []
        for w in (0, 1):
            cells = self.cells[w]
            K = {}
            due = {}
            gapp = lapp = ZERO
            rating = appr = ZERO
            Gm = Bm = ZERO
            refusal = refusal_y1 = ZERO
            delivered = ZERO
            refused_match = ZERO
            for s in SIGNALS:
                g, b = cells[(s, 1)], cells[(s, 0)]
                for C in (1, 0):
                    for Y in (1, 0):
                        lik = self.r if Y == C else 1 - self.r
                        mass = cells[(s, C)] * lik
                        if mass == 0:
                            continue
                        if proc in ('public', 'binding'):
                            l1 = self.r if Y == 1 else 1 - self.r
                            l0 = 1 - self.r if Y == 1 else self.r
                            q = g * l1 / (g * l1 + b * l0)
                        else:
                            q = g / (g + b)
                        v = vote(q, sigma)
                        if proc == 'binding' and Y == 0:
                            v = 'N'
                        lab = Y if labelled else None
                        if (v == 'A' and Y == 1) or (v != 'A' and Y == 0):
                            rating += mass
                        if v == 'A':
                            appr += mass
                            if C == 1:
                                gapp += mass
                            else:
                                lapp += mass
                            K[('X', lab)] = K.get(('X', lab), ZERO) + mass * (1 - self.d)
                            dm = mass * self.d
                            delivered += dm
                            rv, good, bad = (self.r1, 'G', 'g') if C == 1 else (self.r0, 'B', 'b')
                            imm = dm * rv * (1 - self.delta)
                            K[(good, lab)] = K.get((good, lab), ZERO) + imm
                            if C == 1:
                                Gm += imm
                            else:
                                Bm += imm
                            K[('U', lab)] = K.get(('U', lab), ZERO) + dm - imm
                            dd = due.setdefault(lab, {'g': ZERO, 'b': ZERO, 'u': ZERO})
                            dd[bad] += dm * rv * self.delta
                            dd['u'] += dm * (1 - rv)
                        elif v == 'M':
                            K[('M', lab)] = K.get(('M', lab), ZERO) + mass
                        else:
                            K[('N', lab)] = K.get(('N', lab), ZERO) + mass
                            refusal += mass
                            if Y == 1:
                                refusal_y1 += mass
                            if C == 1:
                                refused_match += mass
            fee = self.c + (self.f if labelled else ZERO)
            field = Fr(20, 100) * self.d * (gapp - 2 * lapp) - fee
            out.append(dict(K=K, due=due, field=field, rating=rating, approval=appr,
                            recorded=Gm - 2 * Bm, G=Gm, B=Bm, gapp=gapp, lapp=lapp,
                            refusal=refusal, refusal_y1=refusal_y1, delivered=delivered,
                            refused_match=refused_match))
        self.kern[proc] = out
        return out

    def pending_law(self, proc, lab):
        P = self.pilot(proc)
        law = []
        for w in (0, 1):
            m = P[w]['K'].get(('U', lab), ZERO)
            if m == 0:
                law.append((ZERO, ZERO, ONE))
            else:
                dd = P[w]['due'][lab]
                law.append((dd['g'] / m, dd['b'] / m, dd['u'] / m))
        return tuple(law)

    # ------------------------------------------------------------------ actions
    def actions(self, st):
        h, b, j, k, pend = st
        acts = [('O',), ('F',), ('R',)]
        if h > 0:
            if pend is not None:
                acts.append(('W',))
            if b > 0 and self.allow_audit:
                acts.append(('A',))
            if b > 0 and self.allow_L:
                acts.append(('L',))
            if b > 0 and j > 0:
                for p in self.procs:
                    acts.append(('P', p))
        return acts

    def branches(self, st, a):
        """List of (lam_minus, lam_plus, capacity_factor, new_pending)."""
        h, b, j, k, pend = st
        if a[0] == 'W':
            imm = [((ONE, ONE), ONE, None)]
        elif a[0] == 'A':
            p = self.audit_pos
            imm = [((p[0], p[1]), ONE, None), ((1 - p[0], 1 - p[1]), ONE, None)]
        elif a[0] == 'L':
            p = self.L_pos
            imm = [((p[0], p[1]), ONE, None), ((1 - p[0], 1 - p[1]), ONE, None)]
        else:
            proc = a[1]
            P = self.pilot(proc)
            keys = sorted(set(P[0]['K']) | set(P[1]['K']), key=str)
            imm = []
            for key in keys:
                lm = (P[0]['K'].get(key, ZERO), P[1]['K'].get(key, ZERO))
                if lm == (ZERO, ZERO):
                    continue
                np_ = self.pending_law(proc, key[1]) if key[0] == 'U' else None
                imm.append((lm, TFAC[key[0]], np_))
        if pend is None:
            dues = [((ONE, ONE), ONE)]
        else:
            dues = []
            for i, y in enumerate(('g', 'b', 'u')):
                dues.append(((pend[0][i], pend[1][i]), FFAC[y]))
        out = []
        for (lm, t, np_) in imm:
            for (ly, fy) in dues:
                lam = (lm[0] * ly[0], lm[1] * ly[1])
                if lam == (ZERO, ZERO):
                    continue
                out.append((lam, t * fy, np_))
        return out

    def reward(self, st, a):
        h = st[0]
        if a[0] == 'W':
            return (ZERO, ZERO), (ZERO, ZERO)
        if a[0] == 'A':
            return (-self.audit_fee, -self.audit_fee), (ZERO, ZERO)
        if a[0] == 'L':
            return (-self.L_fee, -self.L_fee), (ZERO, ZERO)
        P = self.pilot(a[1])
        Wr = (P[0]['field'], P[1]['field'])
        if self.score is None:
            Sr = (ZERO, ZERO)
        else:
            t = self.H0 - h
            fac = self.D ** t
            Sr = (fac * P[0][self.score], fac * P[1][self.score])
        return Wr, Sr

    def terminal(self, st, a):
        k = st[3]
        tau = self.tau
        if a[0] == 'O':
            return (ZERO, ZERO)
        if a[0] == 'F':
            return (k - tau, -k - tau)
        return (-k - tau, k - tau)

    # ------------------------------------------------------------------ DP
    def keyof(self, pi, Wv, Sv):
        wW = (1 - pi) * Wv[0] + pi * Wv[1]
        wS = (1 - pi) * Sv[0] + pi * Sv[1]
        obj = (1 - self.lam) * wW + self.lam * wS
        sec = wW if self.lam > 0 else wS
        return (obj, sec)

    def Q(self, st, pi, a):
        if a[0] in ('O', 'F', 'R'):
            return self.terminal(st, a), (ZERO, ZERO)
        h, b, j, k, pend = st
        Wr, Sr = self.reward(st, a)
        Wv = [Wr[0], Wr[1]]
        Sv = [Sr[0], Sr[1]]
        nb = b - (0 if a[0] == 'W' else 1)
        nj = j - (1 if a[0] == 'P' else 0)
        for lam, fac, np_ in self.branches(st, a):
            we = (1 - pi) * lam[0] + pi * lam[1]
            if we > 0:
                pe = pi * lam[1] / we
            else:
                pe = ZERO if lam[0] > 0 else ONE
            child = (h - 1, nb, nj, k * self.D * fac, np_)
            cW, cS, _ = self.best(child, pe)
            for w in (0, 1):
                Wv[w] += lam[w] * cW[w]
                Sv[w] += lam[w] * cS[w]
        return tuple(Wv), tuple(Sv)

    def best(self, st, pi):
        key = (st, pi)
        if key in self.memo:
            return self.memo[key]
        bestk = None
        res = None
        for a in self.actions(st):
            Wv, Sv = self.Q(st, pi, a)
            kk = self.keyof(pi, Wv, Sv)
            if bestk is None or kk > bestk:
                bestk, res = kk, (Wv, Sv, a)
            elif kk == bestk and (Wv, Sv) != res[:2]:
                self.ties.append((st, pi, res[2], a))
        self.memo[key] = res
        return res

    def root(self):
        return (self.H0, self.B0, self.J0, self.K0, None)

    def value(self, pi):
        Wv, Sv, a = self.best(self.root(), pi)
        return (1 - pi) * Wv[0] + pi * Wv[1], Wv, Sv, a

    def first(self, pi, a):
        Wv, Sv = self.Q(self.root(), pi, a)
        return (1 - pi) * Wv[0] + pi * Wv[1], Wv, Sv


# ---------------------------------------------------------------------- reporting helpers
class Checker:
    def __init__(self):
        self.fails = []
        self.n = 0

    def check(self, label, printed, computed, exact=False):
        """printed: decimal string or 'a/b'; agreement to printed precision (half unit)."""
        self.n += 1
        computed = Fr(computed)
        if '/' in printed and not exact:
            exact = True
        pv = Fr(printed)
        if exact:
            ok = computed == pv
        else:
            s = printed.lstrip('-')
            nd = len(s.split('.')[1]) if '.' in s else 0
            ok = abs(computed - pv) <= Fr(1, 2 * 10 ** nd)
        dec = dfmt(computed)
        tag = 'agree' if ok else 'DIFFER'
        print(f"  [{tag}] {label}: printed {printed} | computed {computed} = {dec}")
        if not ok:
            self.fails.append(f"{label}: printed {printed}, computed {computed} = {dec}")
        return ok

    def claim(self, label, cond, detail=''):
        self.n += 1
        tag = 'agree' if cond else 'DIFFER'
        print(f"  [{tag}] {label} {detail}")
        if not cond:
            self.fails.append(f"{label} {detail}")
        return cond

    def finish(self):
        print()
        print(f"{self.n} comparisons, {len(self.fails)} failures")
        if self.fails:
            for f_ in self.fails:
                print("  FAIL:", f_)
            print("RESULT: FAIL")
        else:
            print("RESULT: PASS")


def dfmt(x, n=12):
    x = Fr(x)
    sign = '-' if x < 0 else ''
    x = abs(x)
    q = round(x * 10 ** n)
    s = str(q).rjust(n + 1, '0')
    return f"{sign}{s[:-n]}.{s[-n:]}"


def vec(v):
    return '(' + ', '.join(dfmt(x) for x in v) + ')'


# ---------------------------------------------------------------------- Section 5 checkpoints
def main():
    ck = Checker()
    half = Fr(1, 2)
    print("== Plain menu (A), base parameters ==")
    A = Model()
    root = A.root()
    ck.check("first action stop", "0", A.first(half, ('O',))[0])
    ck.check("first action audit", ".219608160", A.first(half, ('A',))[0])
    ck.check("first action diagnostic", ".2156456928", A.first(half, ('L',))[0])
    vP, wP, _ = A.first(half, ('P', 'plain'))
    ck.check("first action pilot", ".252376112", vP)
    print("   pilot-first world returns", vec(wP))
    A1 = Model(H0=1)
    ck.check("one-date pilot", ".227716", A1.first(half, ('P', 'plain'))[0])
    # pilot law sanity
    P = A.pilot('plain')
    for o, km, kp in (('M', '.35', '.08'), ('N', '.25', '.22'), ('X', '.10', '.175'), ('G', '.099', '.195'),
                      ('B', '.0105', '.0075'), ('U', '.1905', '.3225')):
        ck.check(f"K_-({o})", km, P[0]['K'][(o, None)])
        ck.check(f"K_+({o})", kp, P[1]['K'][(o, None)])
    ck.check("r_P minus", "-.0515", P[0]['field'])
    ck.check("r_P plus", ".0025", P[1]['field'])
    law = A.pending_law('plain', None)
    for i, (lm, lp) in enumerate((("66/127", "26/43"), ("7/127", "1/43"), ("54/127", "16/43"))):
        ck.check(f"due law {'gbu'[i]} minus", lm, law[0][i])
        ck.check(f"due law {'gbu'[i]} plus", lp, law[1][i])

    print("== sec:opt table (after a plain pilot at pi=1/2) ==")
    rows = {'M': ('8/43', '.864', '.54251', '.51081', '.47081'),
            'N': ('22/47', '.768', '.04902', '.08804', '.12695'),
            'X': ('7/11', '.624', '.17018', '.15337', '.11337'),
            'G': ('65/98', '.960', '.31347', '.29093', '.25093'),
            'B': ('5/12', '.480', '.08000', '.06680', '.06059'),
            'U': ('215/342', '.816', '.20996', '.22471', '.20001')}
    for o, (pis, kps, sts, aus, dis) in rows.items():
        km, kp = P[0]['K'][(o, None)], P[1]['K'][(o, None)]
        po = half * kp / (half * km + half * kp)
        kk = A.D * TFAC[o]
        pend = law if o == 'U' else None
        st = (1, 1, 0, kk, pend)
        ck.check(f"{o} posterior", pis, po)
        ck.check(f"{o} k'", kps, kk)
        sv = max((1 - po) * A.terminal(st, (x,))[0] + po * A.terminal(st, (x,))[1] for x in 'OFR')
        ck.check(f"{o} stop", sts, sv)
        for nm, a, pr in (('audit', ('A',), aus), ('diagnostic', ('L',), dis)):
            Wv, _ = A.Q(st, po, a)
            ck.check(f"{o} {nm}", pr, (1 - po) * Wv[0] + po * Wv[1])
        bW, _, ba = A.best(st, po)
        print(f"     best at {o}: {ba} value {dfmt((1-po)*bW[0]+po*bW[1])}")
        if o == 'U':
            Wv, _ = A.Q(st, po, ('W',))
            ck.check("U wait", ".23471", (1 - po) * Wv[0] + po * Wv[1])
    # waiting algebra
    piU = Fr(215, 342)
    kU = fr('0.816')
    S = sum(FFAC[y] * abs(piU * law[1][i] - (1 - piU) * law[0][i]) for i, y in enumerate('gbu'))
    thr = abs(2 * piU - 1) / S
    ck.check("waiting threshold D'", "748/871", thr)
    gain = kU * (fr('0.96') * S - abs(2 * piU - 1))
    ck.check("conditional gain of waiting", "232/9375", gain)
    wU = half * (P[0]['K'][('U', None)] + P[1]['K'][('U', None)])
    ck.check("contribution of waiting", ".00634752", wU * gain)
    # due posteriors
    for i, pr in enumerate(('65/98', '5/12', '40/67')):
        ck.check(f"due posterior {'gbu'[i]}", pr, piU * law[1][i] / (piU * law[1][i] + (1 - piU) * law[0][i]))
    # diagnostic after N contribution
    km, kp = P[0]['K'][('N', None)], P[1]['K'][('N', None)]
    po = Fr(22, 47)
    st = (1, 1, 0, A.D * TFAC['N'], None)
    Wv, _ = A.Q(st, po, ('L',))
    gainN = (1 - po) * Wv[0] + po * Wv[1] - abs(2 * po - 1) * st[3]
    ck.check("diagnostic after N contribution", ".018312592", half * (km + kp) * gainN)
    ck.check("sum .227716+.00634752+.018312592", ".252376112",
             fr('.227716') + wU * gain + half * (km + kp) * gainN)

    print("== sec:cert envelope ==")
    B = (A.value(ZERO)[0], A.value(ONE)[0])
    ck.check("B_-", "1", B[0])
    ck.check("B_+", "1", B[1])
    ends = [ZERO, Fr(126973697, 369458752), Fr(475, 1157), Fr(133, 288), Fr(146730983, 316418478),
            Fr(183491, 352426), Fr(7, 12), Fr(6991775, 11399013), Fr(236509, 367574), Fr(4605569, 6608624), ONE]
    lines = [('1', '-1'), ('.5936841696', '-.224047824'), ('.4536009696', '-.02291784'), ('.4499237856', '-.0186324'),
             ('-.01961536', '.524367584'), ('-.024019144', '.528422024'), ('-.033695944', '.535334024'),
             ('-.257432744', '.67636564'), ('-.26310896', '.6795112'), ('-1', '1')]
    starts = ['F', 'L', 'L', 'L', 'P', 'P', 'P', 'P', 'P', 'R']
    Lf = [(Fr(a), Fr(b)) for a, b in lines]
    for i in range(len(lines)):
        mid = (ends[i] + ends[i + 1]) / 2
        v, Wv, _, a = A.value(mid)
        ck.check(f"row {i} J_- (prior {dfmt(mid,6)})", lines[i][0], Wv[0])
        ck.check(f"row {i} J_+", lines[i][1], Wv[1])
        ck.claim(f"row {i} first action {starts[i]}", a[0] == starts[i] or (starts[i] == 'P' and a[0] == 'P'),
                 f"(DP: {a})")
    # exact envelope: V at every endpoint equals both adjacent lines (convexity then gives equality on intervals)
    for i in range(1, len(ends) - 1):
        e = ends[i]
        v = A.value(e)[0]
        lv = (1 - e) * Lf[i - 1][0] + e * Lf[i - 1][1]
        rv = (1 - e) * Lf[i][0] + e * Lf[i][1]
        ok = (v == lv == rv)
        # endpoints given as fractions: check intersections of exact table lines when table lines are exact
        ck.claim(f"V(endpoint {e}) equals both adjacent lines", ok,
                 f"V={dfmt(v)} left={dfmt(lv)} right={dfmt(rv)}")
    for e, l, r in ((ends[0], None, 0),):
        pass
    v0 = A.value(ZERO)[0]
    ck.claim("V(0) equals first line", v0 == Lf[0][0], dfmt(v0))
    v1 = A.value(ONE)[0]
    ck.claim("V(1) equals last line", v1 == Lf[-1][1], dfmt(v1))
    pis = Fr(146730983, 316418478)
    Vs = A.value(pis)[0]
    ck.check("regret 1-V(pi*)", "2529229044252793/3296025812500000", 1 - Vs)
    ck.check("regret decimal", ".767357171", 1 - Vs)
    mL = Lf[3][1] - Lf[3][0]
    mR = Lf[4][1] - Lf[4][0]
    wL = mR / (mR - mL)
    ck.check("attaining lottery weight on L plan", "28332445/52736413", wL)
    mix = (wL * Lf[3][0] + (1 - wL) * Lf[4][0], wL * Lf[3][1] + (1 - wL) * Lf[4][1])
    ck.check("mixture J_-", ".232642829", mix[0])
    ck.check("mixture J_+", ".232642829", mix[1])

    print("== Review procedures (sec:gate), r=.8, pilot first at pi=1/2 ==")
    M5 = Model(procs=('plain', 'private', 'public', 'binding', 'sponsor'))
    for proc, pr in (('public', '.25217922128'), ('private', '.26966639712'), ('binding', '.14679791248'),
                     ('sponsor', '.06891449600')):
        v, Wv, _ = M5.first(half, ('P', proc))
        ck.check(f"{proc} pilot first", pr, v)
        print("     world returns", vec(Wv))
    H = Model(procs=('public',))
    vH, WH, _, aH = H.value(half)
    ck.check("H optimum", ".25217922128", vH)
    print("     H first action", aH)
    vHP, WHP, _ = H.first(half, ('P', 'public'))
    ck.check("H pilot-first public J_-", ".2195484", WHP[0])
    ck.check("H pilot-first public J_+", ".28481004256", WHP[1])
    AH = Model(procs=('plain', 'public'))
    vAH, WAH, _, aAH = AH.value(half)
    ck.check("AH optimum", ".25340451872", vAH)
    print("     AH first action", aAH, "returns", vec(WAH))
    Hp = Model(procs=('public',), r=ONE)
    ck.check("perfect public, pilot first", ".165881792", Hp.first(half, ('P', 'public'))[0])
    ck.check("perfect public optimum (L, .1804)", ".1804", Hp.value(half)[0])
    Pp = Model(procs=('private',), r=ONE)
    vpp, _, _, app = Pp.value(half)
    ck.check("perfect private optimum", ".29867344", vpp)
    print("     perfect private first action", app)
    Sp = Model(procs=('sponsor',))
    ck.check("sponsor-only optimum (L at .1804)", ".1804", Sp.value(half)[0])
    print("ties with different vectors logged (plain model):", len(A.ties))
    ck.finish()


if __name__ == '__main__':
    main()
