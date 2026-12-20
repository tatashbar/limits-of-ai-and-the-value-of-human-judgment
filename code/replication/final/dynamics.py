"""Fresh two-date checker. Python 3.9+, standard library, no imported policy trees.
All values are in normalized welfare units until the final display.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product

D = F(24, 25)
HALF = F(1, 2)
R = F(4, 5)
SIGNALS = (((33, 7), (26, 9), (11, 14)), ((65, 5), (4, 4), (1, 21)))
TIME = dict(M=F(".9"), N=F(".8"), X=F(".65"), G=1, B=HALF, U=F(".85"))
RELEASE = {"": 1, "g": F(20, 17), "b": F(10, 17), "u": 1}
PROCEDURES = ("plain", "private", "public", "binding", "sponsor")
OFFICES = (("plain",), ("public",), ("plain", "public"))
Z = tuple(product((0, 1), repeat=3))
LCD = (F(".38"), F(".62"))
AUD = (F(3, 8), HALF)
BASE = {"L": (F(".05"), LCD), "D": (F(".01"), AUD)}
HALVES = {(0, 0, 0): HALF, (1, 1, 1): HALF}
CREDIT = (F(0), F(3, 35), HALF, F(29, 35))


@lru_cache(None)
def experiment(kind, bit, r, d, c, credit, vote_accuracy):
    # Keep delayed outcomes inside each visible branch, never as information
    # currently revealed. vote_accuracy may select a one-sided vote pattern.
    show = kind in ("public", "binding")
    visible = show or kind == "private"
    if isinstance(kind, F):
        credit = kind/4 - F(1, 5)
    if kind == "sponsor":
        credit = F(2)
    masses = defaultdict(F)
    field, rating, approvals, score = -c, F(0), F(0), F(0)
    for (good, bad), flag in product(SIGNALS[bit], (0, 1)):
        p = (vote_accuracy if flag else 1-vote_accuracy) if show else HALF
        a, b = good*p, bad*(1-p)
        q = a/(a+b)
        # Lexicographic comparison implements the published tie rule.
        vote = max(((2*q-F(6, 5)+credit, 2, 'A'), (q-F(9, 20), 1, 'M'),
                    (0, 0, 'N')))[2]
        if kind == "binding" and not flag:
            vote = 'N'
        tag = str(flag) if visible else ''
        for match in (0, 1):
            prob = F((bad, good)[match], 100) * (r if match == flag else 1-r)
            if flag == (vote == 'A'):
                rating += prob
            if vote != 'A':
                masses[vote+tag, ''] += prob
                continue
            approvals += prob
            reward = (1 if match else -2)
            verified = R if match else F(2, 5)
            field += prob*d*reward/5
            score += prob*d*reward*verified/2
            masses["X"+tag, ''] += prob*(1-d)
            masses[("G" if match else "B")+tag, ''] += prob*d*verified/2
            masses["U"+tag, ("g" if match else "b")] += prob*d*verified/2
            masses["U"+tag, 'u'] += prob*d*(1-verified)
    assert sum(masses.values()) == 1
    return field, (rating, approvals, score), masses


def ordinary(prior):
    return {(0, 0, 0): 1-prior, (1, 1, 1): prior}


def solve(office, law=HALVES, *, r=R, d=F(3, 4), c=F(".08"), credit=F(0),
          vote_accuracy=None, dates=2, fixed=None, tests=BASE, retention=D,
          toll=0, details=False, profiles=False, surcharge=0):
    """Return a dictionary by first choice or evaluate one prescribed tree.
    For profiles output, enumerate every possible first-stage proxy/welfare
    combination, optimizing welfare after the single pilot.
    """
    menus = {k: tuple(experiment(k, i, r, d, c, credit,
                                 vote_accuracy if vote_accuracy is not None else r)
                      for i in range(2)) for k in office}

    def node(weights, k, path, used):
        # weights[(z, due)] is the unconditional probability of each hidden leaf.
        date = len(path)
        total = sum(weights.values())
        sign = k*sum((2*z[2]-1)*a for (z, _), a in weights.items())
        stop = {"R": sign-total*toll, "F": -sign-total*toll, "O": F(0)}
        opts = dict(stop)
        if fixed:
            chosen = fixed(path)
            if chosen in stop:
                return stop[chosen]
            opts = {}
        active = dict(tests)
        if any(late for _, late in weights):
            active["W"] = (F(0), (F(1), F(1)))
        actions = list(active) + ([] if used else list(office))
        if date == dates:
            actions = []
        if fixed:
            assert chosen in actions
            actions = [chosen]
        if profiles:
            pp = {x: [(y, (F(0),)*3)] for x, y in stop.items()}
        for act in actions:
            launch = act in office
            branches = defaultdict(lambda: defaultdict(F))
            value = F(0)
            scores = [F(0)]*3
            for (z, due), a in weights.items():
                if launch:
                    assert not due
                    field, sc, ker = menus[act][z[date]]
                    value += a*(field - (surcharge if act in ('private','public','binding') else 0))
                    if profiles:
                        for i in range(3):
                            scores[i] += a*D**date*sc[i]
                else:
                    fee, probabilities = active[act]
                    value -= a*fee
                    p = probabilities[z[date]]
                    ker = {("+", ""): p, ("-", ""): 1-p}
                for (record, late), prob in ker.items():
                    if a*prob:
                        branches[record, due][z, late] += a*prob
            if profiles:
                bundle = [(value, tuple(scores))]
            for (obs, due), leaf in branches.items():
                newk = k*retention*TIME.get(obs[0], 1)*RELEASE[due]
                nxt = node(leaf, newk, path+((act, obs, due),), used or launch)
                if profiles:
                    # Future choices following the pilot have no effect on
                    # its score, so their highest welfare suffices.
                    if launch or used or date+1 == dates:
                        best = max(w for w, _ in nxt)
                        bundle = [(w+best, sc) for w, sc in bundle]
                    else:
                        bundle = [(w+v, tuple(x+y for x, y in zip(sc, s2)))
                                  for w, sc in bundle for v, s2 in nxt]
                elif isinstance(act, F):
                    forced = newk*sum((2*z[2]-1)*a for (z, _), a in leaf.items())
                    value += act*forced+(1-act)*nxt
                else:
                    value += nxt
            if profiles:
                pp[act] = bundle
            opts[act] = value
        if profiles:
            return pp if not date else [item for v in pp.values() for item in v]
        return opts if not date and details else max(opts.values())

    return node({(z, ""): p for z, p in law.items() if p}, F(1), (), False)


def rule(name):
    """Encode the actual stated choices, including previously unused paths."""
    def choose(path):
        if not path:
            if name in ("D1", "D2"):
                return "L"
            if name == "audit":
                return "D"
            return "plain" if name == "P0" else "public"
        first, obs, _ = path[0]
        _, last, due = path[-1]
        follow = "R" if last == "+" else "F"
        if name == "audit":
            return follow
        if name in ("D1", "D2"):
            if len(path) == 1:
                return "plain" if obs == "+" else ("F" if name == "D1" else "public")
            if obs == "+":
                return "F" if last == "M" else "R"
            return "R" if last in ("B0", "G0", "N1", "U0", "X0") else "F"
        if name == "P0":
            if len(path) == 1:
                return dict(M="F", B="F", X="R", G="R", N="L", U="W")[obs]
            return follow if obs == "N" else ("F" if due == "b" else "R")
        if len(path) == 1:
            if obs in ("X0", "G0", "B0", "N1"):
                return "R"
            if obs == "U0":
                return "W"
            if name == "ceiling" or obs in ("B1", "M0") or (name == "H1" and obs == "N0"):
                return "F"
            return "L"
        if obs == "U0":
            return "R"
        return "F" if due == "b" else follow
    return choose


def decimal(x, places=6):
    # Round nonnegative or signed rationals to nearest, halves away from zero.
    v = abs(x) * 10**places + HALF
    return F((-1 if x < 0 else 1)*(v.numerator//v.denominator), 10**places)


def check_review():
    assert tuple(solve(o) for o in OFFICES) == tuple(map(F, (".252376112", ".25217922128", ".25340451872")))
    assert solve(("public",), r=F(1), details=True)["public"] == F(".165881792")
    assert solve(("private",), r=F(1)) == F(".29867344")
    assert solve(("public",), r=F(11,18)) == F(74823971,300000000)
    assert solve(("public",), r=F(11,18), vote_accuracy=F(".63")) == F(".38606565")
    p = solve(PROCEDURES, profiles=True)
    rows = [p[k][0] for k in PROCEDURES]
    assert [x for x, _ in rows] == list(map(F, (".252376112", ".26966639712", ".25217922128",
                                               ".14679791248", ".068914496")))
    for key, target in zip(("L","D"), (".26304814112", ".245713182")):
        assert max(w for w, _ in p[key]) == F(target)
    all_scores = set(t for tree in p.values() for t in tree)
    w0, proxy = rows[1]
    assert w0 == max(w for w,_ in all_scores)
    for i, (winner, denominator) in enumerate(((3,7905041), (4,3586641), (2,1512421))):
        assert max(all_scores, key=lambda t: (t[1][i], t[0])) == rows[winner]
        cutoff, w, sc = min(((w0-w)/(w0-w+s[i]-proxy[i]), w, s) for w,s in all_scores
                            if s[i] > proxy[i])
        assert cutoff == F(413641, denominator)
        assert (w, sc) in p["L"]
        assert sc == tuple(map(F, (".7578624", ".600768", ".14658048")))
    assert solve((),tests={"D": BASE["D"]}) == F(".116375")
    assert solve(OFFICES[0],c=F(".185"),d=1) == F(".1818562624")
    print("Disclosures, full five-procedure objectives and all three first ties passed.")


def check_politics():
    table = zip([F(-2), F(-5,28), F(-3,40), F(1,140), F(1,4), F(8,25), F(61,55)],
                ["-.055520",".543790",".227716",".059992",".010504",".129634","-.065"])
    for credit, value in table:
        assert solve(OFFICES[0], dates=1, credit=credit, details=True)["plain"] == F(value)
    assert solve(OFFICES[0], credit=2) == F(".1804")
    for pi, vals in ((HALF,(".06386778",".51534492",".11116606",".01743490")),
                     (F(5008225,11160987),(".06383375",".51064091",".05446852","-.05237864"))):
        choices = solve(CREDIT, ordinary(pi), details=True)
        assert [decimal(choices[k],8) for k in CREDIT] == list(map(F,vals))
        assert max(choices, key=choices.get) == CREDIT[1]
        assert choices[CREDIT[1]]-choices["D"] > F(".03766")
    assert solve((F(0),F(1))) == F(".1804")
    print("Voting switches, commitment cells and both supporting priors passed.")


def check_drift():
    cases = [("D1","P0", F(28332445,52736413),F(146730983,316418478),F(11,24)),
             ("H1","H2", F(203942633,1104157920),F(8614147,18402632),F(85781,176112)),
             ("D2","P0", F(283324450,355535953),F(178303605,355535953),F(85781,176112))]
    for j, (o, (plan1,plan2,x,pi,dj)) in enumerate(zip(OFFICES,cases)):
        m = solve(o, ordinary(pi))
        mix = {z:x*solve(o, {z:F(1)}, fixed=rule(plan1)) +
               (1-x)*solve(o,{z:F(1)},fixed=rule(plan2)) for z in Z}
        assert mix[Z[0]] == mix[Z[-1]] == m
        pairs = [HALVES, *({z:HALF,z2:HALF} for z,z2 in zip(Z[1:4],Z[-2:3:-1]))]
        for law in pairs[1:]+[{z:F(1,3) for z in Z if sum(z)==i} for i in (1,2)]:
            b = solve(o,law)
            assert b == (solve(o) if len(law) == 2 else F(1,3))
            loss = b - sum(mix[z]*p for z,p in law.items())
            assert loss < 1-m-F(".12")
        bmax = max(solve(o, {a:HALF,b:HALF}) for a,b in product(Z[::2],Z[1::2]))
        assert bmax == solve(o)
        adversary = {z:HALF*(1-dj if z[0]==z[2] else dj)*(1-dj if z[1]==z[2] else dj)
                     for z in Z}
        root = solve(o, adversary,details=True)
        assert max(root.values()) == root["D" if j==0 else "public"] == 0
        h,j1,b,b1 = map(F, ("-.00455",".00945","-.624768",".176112") if j else
                        ("-.01","0","-.12",".12"))
        assert h+b1*(1-2*dj) == 0 and 4*b1+2*j1 < F("1.492")
        for z in Z:
            y = solve(o,{z:F(1)},fixed=rule("ceiling" if j else "audit"))
            E,T = 2*z[0]-1,2*z[-1]-1
            assert y == h+j1*E+(b+b1*E)*T
        print("Office", o, "regret", 1-m, "abstention boundary", dj, "passed.")



def check_prior():
    # A fixed strategy has affine value in the prior. Equality on a chord
    # at its midpoint therefore certifies every point of that interval.
    knots = list(map(F, """0 6318720/23277553 126973697/369458752 475/1157
        3451070/8329301 2150110/5021011 219876545/509262597 10273214/23058485
        133/288 146730983/316418478 8614147/18402632 747386750/1496004067
        178303605/355535953 183491/352426 7/12 706990/1192957
        13906786/23351515 182170/299017 6991775/11399013 1717979/2719624
        236509/367574 12560920/18539563 4605569/6608624 1""".split()))
    def at(pi):
        a, h, j = (solve(o,ordinary(pi)) for o in OFFICES)
        assert (j>a) == (knots[1]<pi<knots[12])
        assert (j>max(a,h)) == (knots[6]<pi<knots[12])
        return a,h,j,max(a,h)
    values = [at(q) for q in knots]
    slopes = [set() for _ in OFFICES]
    for i,(lo,hi) in enumerate(zip(knots,knots[1:])):
        mid = at((lo+hi)/2)
        for j,(u,v) in enumerate(zip(values[i],values[i+1])):
            assert 2*mid[j] == u+v
            if j<3:
                slopes[j].add((v-u)/(hi-lo))
    assert list(map(len, slopes)) == [10,11,12]
    assert max((v[2]-v[3],p) for p,v in zip(knots,values)) == (
        F(444615608777463,57508225000000000),F(8614147,18402632))
    print("Prior regions, 33 active payoff lines and largest gain passed.")


def check_accuracy():
    # Generate the vote partition afresh from the two posterior thresholds.
    partition = {HALF,F(1)}
    for rows in SIGNALS:
        for good,bad in rows:
            for threshold in (F(9,20),F(3,4)):
                t = threshold*bad / (threshold*bad + (1-threshold)*good)
                partition.add(max(t,1-t))
    assert len(partition) == 14
    a0,b0,c0 = F(132466823,222824319), F(262642537,328610813), F(27887229,34591222)
    more = {a0, b0, c0, F(2074736,3167567), F(216600389,236829371)}
    points = sorted(partition | more)
    a = F(".252376112")
    def values(r,voter=None):
        h,j,b = [solve(o,r=r,vote_accuracy=voter)
                 for o in (*OFFICES[1:],("binding",))]
        if voter is None or voter == r:
            assert (h>a) == (F(11,20)<r<a0 or F(11,18)<r<b0)
            assert (h==a) == (r<F(27,53) or r in (a0,b0))
            assert (j>a) == (F(11,20)<r<a0 or F(11,18)<r<c0)
            assert (j>max(a,h)) == (F(42,53)<=r<c0)
            expected = (F(".138324912")+F(".0612149856")*r
                        if F(3,4)<=r<F(42,53) else F(".1804"))
            assert b == expected < a
        return h,j,b,max(a,h)
    for point in points:
        values(point)
    for left,right in zip(points,points[1:]):
        mid = (left+right)/2
        u,v,w = values(left,mid),values(mid),values(right,mid)
        assert all(a1+a2==2*a3 for a1,a2,a3 in zip(u,w,v))
    print("Accuracy regions passed including exact ties and one-sided vote limits.")


def check_planes(box, planes, evaluator):
    # Check each candidate optimal cell at all vertices and their average.
    # A maximizer at the average is affine and must be tight at every vertex.
    x0,x1,y0,y1 = box
    boundaries = [(-x0,1,0), (x1,-1,0), (-y0,0,1), (y1,0,-1)]
    def val(plane,p):
        a,b,c = plane
        return a+b*p[0]+c*p[1]
    for plane in planes:
        cuts = boundaries + [tuple(i-j for i,j in zip(plane,q)) for q in planes]
        vertices = set()
        for (a,b,c),(f,g,h) in combinations(cuts,2):
            det = b*h-c*g
            if det:
                p = F(c*f-h*a,det), F(g*a-b*f,det)
                if all(val(t,p)>=0 for t in cuts):
                    vertices.add(p)
        assert vertices
        center = tuple(sum(row)/len(vertices) for row in zip(*vertices))
        for p in vertices|{center}:
            assert evaluator(*p)==val(plane,p)


def check_fees():
    a=(F(".252376112"),0,0)
    l=(F(".1804"),0,0)
    check_planes((F(0),F(1),F(0),F(".25")),[
        (F(".240072592"),F(".12307136"),-1),
        (F(".199513984"),F(".0748422784"),-HALF),l],
        lambda d,c: solve(OFFICES[0], d=d, c=c))
    box=(F(42,53),F(13,16),F(0),F(".17"))
    check_planes(box,[(F(".4624901416"),-F(".2628886504"),-1),
                      (F(".3509891184"),-F(".1660378656"),-HALF),l],
                 lambda r,f: solve(OFFICES[1],r=r,surcharge=f))
    check_planes(box,[(F(".3862348112"),-F(".1660378656"),-HALF),a],
                 lambda r,f: solve(OFFICES[2],r=r,surcharge=f))
    print("Delivery and disclosure fee planes passed on every optimal cell.")



def check_public_identification():
    # Full public pilot records plus known verification probabilities.
    # The amended cases are the only unresolved subtraction.
    def record(x):
        # x=None gives the independent assessment in the original model.
        cells = ([tuple((F(g,500),F(4*b,500))) for g,b in SIGNALS[0]]
                 if x is None else
                 [(x,F(".122")-x), (F(".095")-x,x-F(".002")), (F(".045"),F(".12"))])
        assert tuple(map(sum,zip(*cells))) == (F(".14"),F(".24"))
        visible = defaultdict(F)
        for mass,(s,t) in zip(cells,SIGNALS[0]):
            y, z = mass
            for tag,(g,b) in enumerate((mass, (F(s,100)-y,F(t,100)-z))):
                assert min(g,b) > 0
                q = g/(g+b)
                if tag:
                    assert q>F(3,4)
                    visible['good paid or failed'] += g
                    visible['bad paid or failed'] += b
                elif s==33:
                    assert F(9,20)<=q<=F(3,4)
                    # At the limiting upper endpoint take the one-sided closure.
                    assert (q==F(3,4))==(x==F(".0915"))
                    visible['amended'] += g+b
                else:
                    assert q<F(9,20)
                    visible['refused'] += g+b
        return visible
    xlo, xhi = F(".122")*F(9,20), F(".122")*F(3,4)
    assert record(xlo)==record(None)==record(xhi)
    # Public G has probability .1863. Recover the authorized good mass.
    stock = F(".7")-F(".1863")/(F(".75")*F(".8")/2)
    assert (stock-xhi/2,stock-xlo/2)==(F(".03325"),F(".05155"))
    # Only the public procedure is held fixed, not additional validation arms.
    print("Full public-record match mass on refusals in (.03325, .05155] passed.")


if __name__ == "__main__":
    check_review()
    check_politics()
    check_drift()
    check_prior()
    check_accuracy()
    check_fees()
    check_public_identification()
