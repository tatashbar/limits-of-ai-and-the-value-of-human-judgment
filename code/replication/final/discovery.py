"""Independent exact audit of Section 9 / Appendix E, from the stated primitives.

Run python3 -B replication/final/discovery.py. No solver imports or writes.
Archived numbers/trees are compared only after the relevant problem is built.
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from itertools import product
import json

if not __debug__:
    raise SystemExit("Run without -O")
DIR = Path(__file__).resolve().parents[1] / "discovery" / "results"
OFF = ("A", "H", "AH")
FILE = ("R", "F", "R2")
ALL = ("O", *FILE)
D = Q(24, 25)
THIRD = Q(1, 3)
PRIOR = (THIRD,)*3
STALE = Q(1, 4)
HIGH = Q(3, 4)
ONE = Q(1)
CASES = range(3)


def read(name):
    return json.loads((DIR / (name + ".json")).read_text())


def numbers(v):
    return tuple(map(Q, v))


def dot(x, y):
    assert len(x) == len(y)
    return sum(a*b for a, b in zip(x, y))


def filed(i, action):
    return 0 if action == "O" else 1 if action == FILE[i] else -1


def receipt(i, action):
    # Return expected P,N,adoption,administration in original units at full rollout.
    if action == "O":
        return (Q(0),)*4
    right = action == FILE[i]
    if action == "F":
        hit = Q(3 if right else 1, 20)
        return 3*hit, Q(0), hit, Q(1, 10)
    # Rows of Section 3, counts for executions then failures then substitution.
    good, bad = ((30,20,20),(10,0,20)) if right else ((30,15,25),(10,5,15))
    gp, bp = sum(good[:2]), sum(bad[:2])
    assert Q(gp, gp+bp) >= Q(".75") and Q(good[2], 40) <= Q(".65")
    assert sum(good) == 70 and sum(bad) == 30 and gp+bp == 60
    return (Q(3*good[0]+good[2]+3*bad[2],100), Q(bad[0]+good[2],100),
            Q(4,5), Q(1,20))


@lru_cache(None)
def interview(a, i, high, reach):
    # Closed form after integration over the private participation threshold.
    q = high if a.endswith("+") else Q(1,4)
    if a.startswith("U"):
        r = reach * (Q(".8"),Q(".7"),Q(".5"))[i]
        good, bad = str(i), str((i+1) % 3)
    else:
        yes = int(a[1]) == i
        r = reach * (Q(".96") if yes else Q(".25"))
        good, bad = ("Y","N") if yes else ("N","Y")
    error = (Q(1,4) - Q(3,20)*q) if q < THIRD else Q(0)
    truth = Q(3 if q < THIRD else 4,5)
    return {"miss":1-r, "refuse":r*(1-truth-error), "v"+good:r*q*(truth+error),
            "p"+good:r*(1-q)*truth, "p"+bad:r*(1-q)*error}


@lru_cache(None)
def records(a):
    if a == "G":
        return ("add",)
    if a == "S":
        return tuple("012")
    answers = "012" if a[0] == "U" else "YN"
    return ("miss","refuse")+tuple(m+n for m in "pv" for n in answers)


def distribution(prior=PRIOR, stale=STALE, high=HIGH, reach=ONE, resample=Q(0), perfect=False):
    # One law can also be a signed combination of experiments.
    return ((ONE, tuple(prior), stale, high, reach, resample, perfect),)


@lru_cache(None)
def index(i, z, g, resample, perfect):
    # Full joint mass of this prefix of the archive. No conditional file ratios.
    if not z:
        return ONE
    if perfect:
        return Q(all(j == i for j in z))
    a = Q(1)
    b = Q(1)
    for j in z:
        fresh = Q(8 if i == j else 1,10)
        a *= fresh
        b *= (1-g)*fresh + g*(j == 0)
    return (1-resample)*(g*int(not any(z))+(1-g)*a) + resample*b


@lru_cache(maxsize=20000)
def mass(laws, z, question):
    x = [Q(0)]*3
    for w, p, stale, high, reach, resample, perfect in laws:
        for i in CASES:
            if w*p[i]:
                v = w*p[i]*index(i, z, stale, resample, perfect)
                if question:
                    a, r = question
                    v *= interview(a, i, high, reach).get(r, 0)
                x[i] += v
    return tuple(x)


@lru_cache(None)
def summary(h):
    z = tuple(int(r) for a,r in h if a == "S")
    local = next(((a,r) for a,r in h if a[0] in "QU"), ())
    extra = (2 in z or ("G","add") in h
             or bool(local and local[0][0] == "U" and local[1] in ("p2","v2")))
    last = next((a for a,r in h[::-1] if a != "G"), None)
    return z, local, extra, last


@lru_cache(None)
def alternatives(h, office, budget, dates, waiver, forced, lag, pooled):
    z, local, extra, last = summary(h)
    endings = ALL if extra else ALL[:3]
    if forced and not (z and local):
        endings = ()
    candidates = {}
    if len(z) < 2:
        candidates["S"] = 10 if office == "H" else 2
    if not extra:
        candidates["G"] = 1
    if not local:
        for name in ("U","Q0","Q1") + (("Q2",) if extra else ()):
            for strength in "-+":
                candidates[name+strength] = 3+(name=="U")+9*(office=="A")+2*(strength=="+")
    proposals = {}
    for a, price in candidates.items():
        switch = bool(last and a != "G" and (a == "S") != (last == "S"))
        reserve = price + 2*switch
        if switch and a == "S" and waiver and local[1] in ("miss","refuse"):
            reserve -= 1
        duration = 1 + lag*switch
        if reserve > budget or duration > dates:
            continue
        follow = {}
        for o in records(a):
            disagree = False
            if switch:
                label, (q,r) = (o,local) if a == "S" else (str(z[-1]),(a,o))
                if r not in ("miss","refuse","null"):
                    expected = label if q[0]=="U" else ("Y" if q[1]==label else "N")
                    disagree = r[1] != expected
            key = "null" if pooled and o in ("miss","refuse") else o
            follow[key] = (h+((a,key),), price+switch+disagree, duration)
        proposals[a] = follow
    return endings, proposals


def solve(office, laws=None, budget=10, dates=3, waiver=False, forced=False,
          lag=1, tree=None, log=None, pooled=False):
    # Enumerate from each history, placing every bill at the leaves.
    if laws is None:
        laws = distribution()

    def visit(h, wallet, time, given):
        endings, proposals = alternatives(h, office, wallet, time, waiver, forced, lag, pooled)
        z, local, _, _ = summary(h)
        if local and local[1] == "null":
            x = tuple(a+b for a,b in zip(mass(laws,z,(local[0],"miss")),
                                          mass(laws,z,(local[0],"refuse"))))
        else:
            x = mass(laws,z,local)
        if isinstance(given, str):
            assert given in endings
            endings, proposals = (given,), {}
        elif given is not None:
            a, = given
            assert a in proposals and set(given[a]) == set(proposals[a])
            endings, proposals = (), {a:proposals[a]}
        age, spent = dates-time, Q(budget-wallet,100)
        if log is not None and isinstance(given,str):
            log.append((x,given,age,spent))
        values = {a:sum(x[i]*(D**age*filed(i,a)-spent) for i in CASES) for a in endings}
        for a, children in proposals.items():
            total = Q(0)
            for o, (child, charge, delay) in children.items():
                branch = None if given is None else given[a][o]
                v = visit(child, wallet-charge, time-delay, branch)
                if not v:
                    break
                total += max(v.values())
            else:
                values[a] = total
        return values
    return visit((), budget, dates, tree)


def optimal(*args, **kwargs):
    return max(solve(*args, **kwargs).values())


def check_receipts(o, w):
    leaves = []
    v = optimal(o, tree=w["tree"],log=leaves)
    m = dict.fromkeys(("coverage","adoption","eligible","other","treasury","false_cost",
                       "false_alarm","correct_rewritten","abstain","detected","spend"),0)
    assert sum(sum(x) for x,_,_,_ in leaves) == 1
    for x,a,t,fee in leaves:
        for i,b in enumerate(x):
            P,N,M,C = receipt(i,a)
            assert 20*(P-2*M-C) == filed(i,a)
            s = b*D**t
            m["coverage"] += s*P/3
            m["adoption"] += s*M
            m["eligible"] += s*20*(P-2*M)
            m["other"] += s*20*(N-2*M)
            m["treasury"] += s*20*(4*M-P-N-C)-b*fee
            m["spend"] += b*fee
            m["false_cost"] += 2*s*(i == 0 and a in ("F","R2"))
            m["false_alarm"] += b*(i == 0 and a in ("F","R2"))
            m["abstain"] += b*(a=="O")
            m["detected"] += b*(i>0 and a==FILE[i])
            m["correct_rewritten"] += b*(i==2 and a=="R2")
    m.update(persistence=1-m["adoption"], excluded=m["adoption"]-m["coverage"],
             missed=1-m["coverage"], net=2*m["eligible"]+m["other"]+m["treasury"])
    assert m["net"] == v
    assert all(v==Q(w["average"][k]) for k,v in m.items())


def benchmark():
    w = read("workflows")
    for o in OFF:
        check_receipts(o,w["base"][o])
    for b in range(22):
        v = []
        for o in OFF:
            best = solve(o,budget=b)
            ref = w["budget"][str(b)][o]
            assert best == {a:Q(t) for a,t in ref["first_actions"].items()}
            assert optimal(o,budget=b,tree=ref["tree"]) == max(best.values()) == Q(ref["value"])
            v.append(max(best.values()))
        assert (v[2]>max(v[:2])) == (b>=7)
    for t in range(5):
        for o in OFF:
            assert optimal(o,dates=t)==Q(w["deadline"][str(t)][o]["value"])
    for j in OFF:
        assert optimal(j, distribution((0,0,1)),budget=1,dates=1)==Q(".95")
        assert optimal(j, distribution((0,0,1)),budget=0)==0
        for g,b in product((0,1),range(17)):
            law = distribution(numbers((".6",0,".4")),g,perfect=not g)
            value = optimal(j,law,budget=b)
            if str(b) in w["wrong"][str(g)]:
                assert value==Q(w["wrong"][str(g)][str(b)][j]["value"])
            if g:
                surcharge = 9*(j=="A")
                correct = Q(".2") if b<3+surcharge else (
                    Q(".44646") if b==3+surcharge else Q(".716098475") if b<6+surcharge
                    else Q(".8078096")) - Q(surcharge,100)
                assert value == correct
    for i,g in product(CASES,(Q(0),STALE,ONE)):
        assert sum(index(i,z,g,0,False) for z in product(CASES,repeat=2))==1
    assert index(1,(0,0),STALE,0,False)==Q(".2575")
    assert index(1,(0,0),STALE,1,False)==Q(".325")**2
    for b,success in ((3,"0"),(4,".80078125"),(6,".95")):
        t = w["wrong"]["1"][str(b)]["H"]["tree"]
        for i,expected in ((2,Q(success)), (0,Q(".04") if b>3 else 0)):
            log=[]
            optimal("H",distribution(tuple(Q(k==i) for k in CASES),ONE),budget=b,tree=t,log=log)
            assert sum(x[i] for x,a,age,bill in log if a=="R2")==expected
    assert optimal("AH",budget=9,waiver=True)==Q(".6002016")
    assert optimal("AH",forced=True)==Q(".5424608")
    assert not solve("AH",forced=True,budget=6) and not solve("AH",forced=True,dates=2)
    assert optimal("AH",lag=2)==Q(".452")
    print("PASS appointment, file, budget, time, reserve, household and wrong-diagnosis checks")


def controls():
    # Test the role of dependence while holding all one-batch likelihoods fixed.
    one = {"S":{"0":"R","1":"F","2":"R2"}}
    twice = {"S":{"0":one,"1":"F","2":"R2"}}
    cut, cross = Q(157,2016), Q(1657,2016)
    trees = read("workflows")["base"]
    for x in (Q(0), cut, cross, ONE):
        law = distribution(resample=x)
        a = Q(".332")
        b = Q(".31944")+Q(".16128")*x
        assert optimal("A",law,tree=one)==a and optimal("A",law,tree=twice)==b
        assert (b==a)==(x==cut) and (b==Q(".452"))==(x==cross)
        assert tuple(optimal(o,law) for o in OFF)==(max(a,b),Q(".452"),Q(".6002016"))
        for o in OFF[1:]:
            t = trees[o]["tree"]
            assert optimal(o,law,tree=t)==optimal(o,law)
    pooled = {"U+":{**{m+str(i):FILE[i] for i in CASES for m in "pv"},
                    "null":{"S":{"0":"O","1":"F","2":"R2"}}}}
    assert tuple(optimal(o,pooled=True) for o in OFF)==numbers((".332",".452",".583096704"))
    assert optimal("AH",tree=pooled,pooled=True)==Q(".583096704")
    assert Q(".6002016")-Q(".583096704")==Q(".017104896")
    print("PASS two controls: paired file errors at constant marginal accuracy and pooled nulls")


def continuous():
    env = read("regions")
    for name,cut,peak,gain,count in (
            ("new",Q(2455269,3200759),Q(2329,6887),Q(320266011,2152187500),23),
            ("stale",Q(223991,239616),Q(13,112),Q(1987291,10937500),10),
            ("reach",Q(625275,2859142),Q(49,64),Q(421609,2500000),7)):
        ref = env[name]
        def experiment(x):
            if name=="new":
                return distribution(((1-x)/2,(1-x)/2,x))
            return distribution(**{name:x})
        curves = ref["curves"]
        grid = set()
        for o,rows in curves.items():
            end = Q(0)
            for l,r,vector,tree in rows:
                a,b = Q(l),Q(r)
                assert end==a and a<b
                grid.update((a,b))
                end = b
                left,right = numbers(vector)
                assert left==optimal(o,experiment(Q(0)),tree=tree)
                assert right==optimal(o,experiment(ONE),tree=tree)
                for x in (a,b):
                    assert left*(1-x)+right*x == optimal(o,experiment(x))
            assert end==1
        def value(o,x):
            for l,r,vector,_ in curves[o]:
                if Q(l)<=x<=Q(r):
                    return dot(numbers(vector),(1-x,x))
            raise AssertionError
        nodes=sorted(grid)
        for x,y in zip(nodes,nodes[1:]):
            f=value("A",x)-value("H",x)
            g=value("A",y)-value("H",y)
            if f*g<0:
                grid.add(x+(y-x)*f/(f-g))
        assert len(grid)==count and cut in grid and peak in grid
        assert sorted(grid)==[Q(row[0]) for row in ref["nodes"]]
        scores = {}
        for row in ref["nodes"]:
            x,a,b,c,d = numbers(row)
            assert (a,b,c)==tuple(value(o,x) for o in OFF)
            assert d==c-max(a,b)>=0
            assert (d>0)==(x>cut if name=="reach" else x<cut)
            scores[x] = d
        assert scores[peak]==max(scores.values())==gain
    print("PASS all policy and gain intersections for prior, staleness and reach")


def incentives():
    coeffs = ((1,0,0),(Q(-5,4),3,Q(-3,4)),(1,-3,3))
    w = read("workflows")
    for j,coeff in enumerate(coeffs):
        laws = tuple((Q(v),PRIOR,STALE,STALE+Q(k,36),ONE,0,False)
                     for k,v in enumerate(coeff))
        assert optimal("A",laws)==Q(".332")
        assert optimal("AH",laws)==Q(11112236609,24000000000)
        h = solve("H",laws)
        assert h.pop("U+")==numbers((".256","101/375","211/750"))[j]
        assert max(h.values())==Q(".276")
        for o,b in (("AH",7),("H",4)):
            tree=w["budget"][str(b)][o]["tree"]
            assert optimal(o,laws,tree=tree)==(Q(".276") if o=="H" else Q(11112236609,24000000000))
        honest = {"U+":{**{m+str(i):FILE[i] for i in CASES for m in "pv"},
                         "miss":"O","refuse":"O"}}
        assert optimal("H",laws,tree=honest)==numbers((".256","101/375","211/750"))[j]
    for q in (THIRD,ONE):
        assert tuple(optimal(o,distribution(high=q)) for o in OFF)==numbers((".332",".452",".6002016"))
    print("PASS signed Bernstein coefficient bounds, thresholds and truthful tie")


def robust():
    data = read("robust")
    w = read("workflows")["base"]
    @lru_cache(None)
    def pay(o, law, tree):
        return optimal(o,law,tree=json.loads(tree) if tree else None)
    @lru_cache(None)
    def best(o,laws):
        return optimal(o,laws)
    def verify(game,allowed,laws,oracle):
        mu = numbers(game["adverse"])
        assert sum(mu)==1 and min(mu)>=0
        expected = [Q(0)]*len(laws)
        total = Q(0)
        for weight,o,vector,tree in game["plans"]:
            assert o in allowed and Q(weight)>0
            total += Q(weight)
            vector = numbers(vector)
            assert vector == tuple(pay(o,law,json.dumps(tree)) for law in laws)
            for i,z in enumerate(vector):
                expected[i]+=Q(weight)*z
        assert total==1 and tuple(expected)==numbers(game["pay"])
        assert min(expected)==Q(game["floor"])
        upper = max(a-b for a,b in zip(oracle,expected))
        mixture = tuple((v,*law[0][1:]) for v,law in zip(mu,laws) if v)
        lower = dot(mu,oracle)-max(best(o,mixture) for o in allowed)
        assert upper==lower==Q(game["regret"])
    for case,rows in data.items():
        if case=="cutoff":
            continue
        laws = [distribution(numbers(p),Q(g)) for g,p in rows["points"]]
        oracle = {o:tuple(pay(o,law,None) for law in laws) for o in OFF}
        common = oracle["AH"]
        assert all(common[i]==max(oracle[o][i] for o in OFF) for i in range(len(laws)))
        for o in OFF:
            assert oracle[o]==numbers(rows["oracle"][o])
            verify(rows["common"][o],(o,),laws,common)
            verify(rows["within"][o],(o,),laws,oracle[o])
            carry=tuple(pay(o,law,json.dumps(w[o]["tree"])) for law in laws)
            assert carry==numbers(rows["carry"][o]["value"])
            assert max(a-b for a,b in zip(common,carry))==Q(rows["carry"][o]["regret"])
        verify(rows["standalone"],OFF[:2],laws,common)
        verify(rows["lottery"],OFF,laws,common)
    assert Q(data["quarter"]["common"]["AH"]["regret"]) < Q(".397135560")
    assert Q(data["zero"]["standalone"]["regret"]) > Q(".428794511")
    print("PASS all eight law collections, upper and lower optimality certificates and carried rules")


def cutoff():
    y = tuple(Q(t,2918471669) for t in (1033635819,1287554645,597281205))
    weights = tuple(Q(t,8755415007) for t in (413255500,7157589817,1184569690))
    assert sum(y)==sum(weights)==1
    u = Q(64048340193,145923583450)
    regret = Q(158582307419,291847166900)
    cap = Q(1092561961,1204112404)
    rows = tuple(map(numbers,((".76802",".834336","-.98302"),(".324",".4776",".5544"),
                              (".7798",".19812",".36808"))))
    assert all(dot(y,r)==u for r in rows)
    oracle = (Q(".95"),Q(1),Q(1))
    assert all(x-dot(weights,v)==regret for x,v in zip(oracle,zip(*rows)))
    a,b,c = (t-s for s,t in zip(rows[0],rows[1]))
    d,e,f = (t-s for s,t in zip(rows[0],rows[2]))
    assert (b*f-c*e)-(a*f-c*d)+(a*e-b*d)==Q(8755415007,6250000000)
    p = (y[2],y[1],y[0])
    assert max(optimal(o,distribution(p)) for o in OFF[:2])==u
    for j,(_,o,v,tree) in enumerate(read("robust")["fixed"]["common"]["H"]["plans"]):
        assert numbers(v)==rows[j] and o=="H" and '"S"' not in json.dumps(tree)
    plan = {"U+":{**{m+str(i):FILE[i] for i in CASES for m in "pv"},
                   "refuse":"O","miss":{"S":{"0":"O","1":"F","2":"R2"}}}}
    def point(i):
        return tuple(Q(j==i) for j in CASES)
    for i in CASES:
        v0,v1 = (optimal("AH",distribution(point(i),g),tree=plan) for g in (0,1))
        assert (v1>v0 if i==0 else v1<v0)
    def adverse(c):
        return tuple((p[i],point(i),c if i else 0,HIGH,ONE,0,False) for i in CASES)
    lo,hi = (optimal("AH",adverse(z),tree=plan) for z in (0,1))
    assert lo==Q(279444839984661,456011198281250) and hi==Q(192055178151957,456011198281250)
    assert (lo-u)/(lo-hi)==cap and optimal("AH",adverse(cap))==u
    print("PASS sharp robust cutoff", cap, "and exact boundary equality")


if __name__ == "__main__":
    benchmark()
    controls()
    continuous()
    incentives()
    robust()
    cutoff()
