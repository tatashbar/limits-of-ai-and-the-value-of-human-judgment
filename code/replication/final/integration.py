"""Independent rational check for Section 11. Run with python3, no inputs.

Build the upper payoff hull by summing contingent plans one outcome at a
time. Keep both cause ledgers at each vertex. This does not call the paper's
optimizer or read its output. Printed numbers use floats only for display.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

Z, H, I = Q(0), Q(1, 2), Q(1)
FEE, CAP, D = Q(1, 5), Q(24, 25), Q(9, 10)
FIXED, ALL, WITHOUT, FAST = "0", "01234", "012", "04"
# Each vector consists of the six lines for cause 1 then for cause 0.
# Lines are eligible, other, treasury, adoption, coverage, and field use.
ZERO = (Z,) * 12
def scale(a, x):
    return tuple(a * i for i in x)
def add(x, y):
    return tuple(i + j for i, j in zip(x, y))
def mix(a, x, y):
    return add(scale(a, x), scale(I-a, y))
def net(x):
    return 2*x[0] + x[1] + x[2]
def value(x, t):
    return (1-t)*net(x) + t*net(x[6:])
def slope(x):
    return net(x[6:]) - net(x)
def field(x, t):
    return (1-t)*x[5] + t*x[11]
def draw(x,t):
    a, b, c, d, e, _ = mix(t, x[6:], x[:6])
    return a,b,c,d,1-e

def ordinary(channel, cause):
    if channel == "R":
        bad = Q(4+cause,20)
        full = Q(7,10)-bad
        adop, paid, other, bill = Q(4,5), 3*full+bad, Q(1,10)+bad, 1
    else:
        adop = full = Q(1+2*cause,20)
        paid,other,bill = 3*adop,Z,2
    flow = (20*(paid-2*adop),20*(other-2*adop),20*(4*adop-paid-other)-bill,adop,paid/3,Z)
    assert net(flow) == (1 if channel == "RF"[cause] else -1)
    return flow,full

@lru_cache(None)
def settlement(channel, charter, b):
    # Normalize current flow and solve the two scalar discounted recurrences
    # per account. Charge changes on arrival at the next state, never twice.
    g = (Z,FEE,Q(3,4),FEE,Q(3,4))[int(charter)]
    r = int(charter in "34")
    active,full = ordinary(channel,b)
    certified,_ = ordinary("RF"[b],b)
    petition = Q(4,5)*(1-full) if D*g*(-active[1]/20) >= Q(1,10) else Z
    hit = r*H
    stop = g*petition
    lines = []
    for n,(current,target) in enumerate(zip(active,certified)):
        transition = (1-D)*Q(1,10)*(n==2)
        suspended = (D*hit*(target-transition)-(1-D)*FEE*r*(n==2))/(1-D*(1-hit))
        current -= Q(1,50)*petition*(n==1)
        lines.append(((1-D)*current+D*stop*(suspended-transition))/(1-D*(1-stop)))
    return tuple(lines)

@lru_cache(None)
def stops(menu):
    pairs = {"O": ZERO}
    for j in "RF":
        for g in menu:
            pairs[j+g] = settlement(j,g,1)+settlement(j,g,0)
    return pairs

def hull(plans):
    # Upper convex envelope in slope-intercept coordinates.
    ordered = sorted(plans, key=lambda p: (slope(p[0]),-net(p[0])))
    stack = []
    for row,name in ordered:
        m = slope(row)
        if stack and m == stack[-1][0]:
            continue
        while stack:
            old, left, prev, _ = stack[-1]
            join = (net(prev) - net(row))/(m-old)
            if join > left:
                break
            stack.pop()
        stack.append((m, join if stack else Z, row, name))
    return [(left,x,name) for _,left,x,name in stack if left < 1]

def scans(first,b):
    chance = Q(1,4)
    reliable = [Q(1+7*(i==b),10) for i in range(3)]
    if first is not None:
        chance = ((chance if first == 0 else Z) /
                  ((chance if first == 0 else Z) + (1-chance)*reliable[first]))
    return {str(i): (i==0)*chance+(1-chance)*reliable[i] for i in range(3)}

def interview(action,b):
    plus = action[-1] == "+"
    if action.startswith("U"):
        contact = Q(8-b,10)
        true,false = str(b),str(b+1)
    else:
        match = int(action[1])==b
        contact = Q(96 if match else 25,100)
        true,false = (("Y","N") if match else ("N","Y"))
    # On low effort, a quarter of respondents will lie and answer with
    # probability .85. A checked lie gets corrected before use.
    q = Q(3 if plus else 1,4)
    lie = Z if plus else Q(17,80)
    honest = Q(4 if plus else 3,5)
    answer = lie+honest
    return {"x":1-contact,"d":contact*(1-answer),
            "v"+true:contact*q*answer, "p"+true:contact*(1-q)*honest,
            "p"+false:contact*(1-q)*lie}

@lru_cache(None)
def outcomes(a,first):
    laws = [scans(first,b) if a=="S" else interview(a,b) for b in (1,0)]
    assert all(sum(d.values())==1 for d in laws)
    return [(z,tuple(d.get(z,Z) for d in laws)) for z in sorted(set.union(*map(set,laws)))
            if any(d.get(z,0) for d in laws)]

def conflict(a,z,k):
    if z in ("x","d"):
        return False
    if a[0]=="U":
        return int(z[1])!=k
    return (z[1]=="Y") != (int(a[1])==k)

FIELDS = ("Q0+","Q1+","Q0-","Q1-","U+","U-")
def price(a):
    return 2 if a=="S" else 3+(a[0]=="U")+2*(a[-1]=="+")
def continuations(a,office):
    # With nine points neither standalone can buy the other specialty.
    # One mixed pair consumes all dates and must reserve two extra points.
    if a=="S":
        return ["S"] + ([b for b in FIELDS if price(b)+2+2<=9] if office=="AH" else [])
    return ["S"] if office=="AH" and price(a)+2+2<=9 else []

@lru_cache(None)
def action(menu,office,f,a,prior=None):
    mixed = prior is not None and prior[0]!=a
    days = 1 if prior is None else 2+mixed
    first = int(prior[1]) if prior and prior[0]==a=="S" else None
    partial = [(ZERO,())]
    for z,prob in outcomes(a,first):
        fee = Q(price(a),100) + f*(a!="S")
        if mixed:
            disagreement = (conflict(prior[0],prior[1],int(z)) if a=="S" else
                            conflict(a,z,int(prior[1])))
            fee += Q(1+disagreement,100)
        bill = (Z,Z,-fee,Z,Z,Q(a!="S"))*2
        choices = [(scale(CAP**days,x),label) for label,x in stops(menu).items()]
        if prior is None:
            for b in continuations(a,office):
                choices += action(menu,office,f,b,(a,z))
        terms = []
        for x,label in choices:
            paid = add(x,bill)
            y = scale(prob[0],paid[:6])+scale(prob[1],paid[6:])
            terms.append((y,label))
        vals = [(add(x,y),path+((z,label),)) for (x,path),(_,y,label) in product(partial,hull(terms))]
        partial = [(x,tag) for _,x,tag in hull(vals)]
    return [(x,(a,tag)) for x,tag in partial]

@lru_cache(None)
def cases(menu,office="AH",f=FEE):
    actions = (["S"] if "A" in office else []) + (list(FIELDS) if "H" in office else [])
    return {"stop":[(x,label) for label,x in stops(menu).items()],
            **{a:action(menu,office,f,a) for a in actions}}
def frontier(menu,office="AH",f=FEE):
    offices = ["A","H"] if office=="either" else [office]
    return hull([p for o in offices for items in cases(menu,o,f).values() for p in items])

def informed(env,t):
    return max(value(x,t) for _,x,_ in env)
def solve(env,oracle,l=Z,u=I):
    # At adverse mean t match the oracle chord's slope by mixing neighboring
    # feasible lines. Allow different own and common benchmarks.
    c = (informed(oracle,u)-informed(oracle,l))/(u-l)
    points = {l,u}|{s for s,_,_ in env if l<s<u}
    gap = lambda t: informed(oracle,l)+c*(t-l)-informed(env,t)
    t=max(points,key=gap)
    active=[(x,k) for _,x,k in env if value(x,t)==informed(env,t)]
    x,a = active[0]
    y,b = active[-1]
    p = I if x==y else max(Z,min(I,(slope(y)-c)/(slope(y)-slope(x))))
    row = mix(p,x,y)
    assert max(informed(oracle,s)-value(row,s) for s in [l,u])==gap(t)
    return gap(t),t,row,p,a,b

def check(x,expected):
    places=len(expected.partition(".")[2])
    assert abs(x-Q(expected)) <= Q(1,2*10**places), (float(x),expected)
def checks(xs,expected):
    targets=expected.split()
    assert len(xs)==len(targets)
    for x,v in zip(xs,targets):
        check(x,v)
def render(x):
    return " ".join(f"{float(i):.9f}" for i in x)

def premium(menu,expected):
    auto = frontier(menu,"A")
    _,t,row,_,_,_=solve(auto,auto)
    floor = value(row,t)
    assert min(x[0] for x in auto) == 0
    # Verify a proposed exact price directly by dual feasibility and a
    # simultaneous tie with a tree having positive field exposure.
    plans = [x for items in cases(menu,"AH",expected).values() for x,_ in items]
    assert max(value(x,t) for x in plans)==floor
    assert any(value(x,t)==floor and field(x,t)>0 for x in plans)
    assert any(value(x,t)==floor and slope(x)<0 for _,x,_ in auto)
    assert any(value(x,t)==floor and slope(x)>0 for _,x,_ in auto)
    if menu in (FIXED,ALL):
        costs = [Z,expected]
        if menu==FIXED:
            costs.insert(1,max(value(x,t) for x,_ in cases(menu,"AH",Z)["Q0+"])-floor)
            check(costs[1],".382434")
        for paid in costs[:-1]:
            winner = max((value(x,t),field(x,t),k) for k,items in cases(menu,"AH",paid).items() for x,_ in items)
            best,n,source = winner
            assert source==("Q0+" if paid==0 else "S")
            if paid:
                check(best-floor,".135973")
            assert paid+(best-floor)/n==costs[costs.index(paid)+1]
    print("field",menu,render((t,floor,expected)))

def gaps(env,delta,z):
    return tuple(solve(env,env,l,u)[0] if u>l else Z
                 for l,u in [(Z,min(I,z+delta)),(max(Z,z-delta),I)])

def equalize(a):
    # Solve A z = 1 and normalize z. No numerical tolerances.
    b = [list(row)+[I] for row in a]
    for j in range(len(b)):
        k = next(k for k in range(j,len(b)) if b[k][j])
        b[j],b[k] = b[k],b[j]
        b[j] = list(scale(1/b[j][j],b[j]))
        for i in range(len(b)):
            if i!=j:
                b[i]=list(add(b[i],scale(-b[i][j],b[j])))
    z = [row[-1] for row in b]
    assert min(z)>0
    return I/sum(z),scale(I/sum(z),z)

def private_design(env,fee,active,interior):
    # Alternative authority. A private coin chooses a pair of efficient
    # continuation lines. If the two indices agree, decline the purchase.
    lines = [x for _,x,_ in env]
    pairs = [(i,j) for i in range(len(lines)) for j in range(i,len(lines))]
    def cross(i,j):
        return (net(lines[i])-net(lines[j]))/(slope(lines[j])-slope(lines[i]))
    points = {Z,I}|{cross(i,j) for i,j in pairs if i!=j}
    assert all(0<=t<=1 for t in points)
    def loss(t,ij):
        i,j = ij
        return informed(env,t)-max(value(lines[i],t),value(lines[j],t))+fee*(i!=j)
    rows = [Z]+[cross(i,j) for i,j in interior]+[I]
    mat = [[loss(t,ij) for ij in active] for t in rows]
    v,p = equalize(mat)
    w,q = equalize(zip(*mat))
    assert v==w and sum(p)==sum(q)==1
    assert max(sum(a*loss(t,ij) for a,ij in zip(p,active)) for t in points)==v
    assert min(sum(b*loss(t,ij) for b,t in zip(q,rows)) for ij in pairs)==v
    buy = sum(a for a,(i,j) in zip(p,active) if i!=j)
    print("private design, fee / risk / order probability", render([fee,v,buy]))
    print("   pairs and probabilities",active,render(p))
    print("   adverse types and probabilities",render(rows),render(q))
    return v,buy

def main():
    check(max(min(net(x),net(x[6:])) for label,x in stops(ALL).items() if label[0]=="R"),".317179")
    assert [net(stops(ALL)["R4"][i:]) for i in (6,0)]==[Q(8398,10175),Q(3148,9925)]
    initial = hull(cases(ALL,"none")["stop"])
    _,_,constant,p,_,_=solve(initial,initial)
    assert p==Q(205277,1013172) and slope(constant)==0
    check(net(constant),".455524")
    fixed = Q(10740564421501,15921917187500)
    choice = Q(62366371594431987,368417327406250000)
    for menu,fee in ((FIXED,fixed),(WITHOUT,fixed),(ALL,choice),(FAST,choice)):
        premium(menu,fee)

    expected = ["0.465023 .5837 .7696","0.623600 .4783 .8394","0.624517 .4786 .8399",
                "0.676259 .5521 .8312","0.630268 .4922 .8421","0.676259 .5521 .8312"]
    groups = ["2.751 -6.558 1.681 .1713 .8399","1.874 -23.909 20.786 .7352 .4786",
              "2.425 -7.078 2.905 .1925 .8312","1.621 -20.536 17.970 .6313 .5521",
              "2.823 -5.750 .957 .1445 .8566","2.261 -9.992 6.000 .2871 .7709",
              "1.859 -16.303 13.115 .4941 .6396","1.831 -23.581 20.771 .7253 .4859"]
    for menu in [FIXED,ALL]:
        oracle = frontier(menu)
        for office in ["A","H","AH"]:
            env = frontier(menu,office)
            loss,t,row,p,left,right = solve(env,oracle)
            assert slope(row)==0
            checks((1-loss,1-row[10],1-row[4]),expected.pop(0))
            if office=="AH":
                for s in (Z,I):
                    checks(draw(row,s),groups.pop(0))
                check(draw(row,H)[4],".659281" if menu==FIXED else ".691686")
                print("policy",menu,render((loss,t,p)),left,right)
                if menu==FIXED:
                    assert p==Q(1000000,5262419)
                    assert draw(row,Z)[3]==Q(1127141121,6578023750)
                else:
                    check(p,".493365")
        for f in (Z,FEE):
            a,h,ah = [frontier(menu,o,f) for o in ("A","H","AH")]
            expect = {("0",Z):".823600 .828428",("0",FEE):".623600 .628428",
                      (ALL,Z):".839117 .839117",(ALL,FEE):".683817 .683817"}
            checks([max(informed(a,H),informed(h,H)),informed(ah,H)],expect[menu,f])
            if menu==ALL and f==0:
                checks([I-solve(env,env)[0] for env in (ah,h)],".835417 .829357")
    for f in (Q(17,100),FEE):
        env = frontier(FIXED,"AH",f)
        loss,t,row,p,*_=solve(env,env)
        check(1-loss+f,".824517475")
        check(t,".547785154")
        assert p in (Q(1000000,5262419),1-Q(1000000,5262419))
        base = frontier(FIXED,"either",f)
        assert 1-solve(base,base)[0]==Q(".8236")-f
        rival,name=max((value(x,t),k) for k,v in cases(FIXED,"AH",f).items()
                       if k!="Q0+" for x,_ in v)
        assert name=="Q1+" and 1-loss-rival>Q(".0018")
    for menu,target in zip("1234",(".225007",".010431",".543296",".591916")):
        env=frontier(menu)
        _,_,row,*_=solve(env,env)
        check(min(value(row,Z),value(row,I)),target)
    env=frontier(ALL)
    checks([s for s,_,_ in env],"0 .119891 .272238 .291214 .415718 .485269 .742516 .749537 .882933 .925948")
    loss,t,row,*_=solve(env,env)
    check(loss,".32374118925")
    assert slope(row)==0
    for ds,target in zip(("0",".05",".10",".25",".50"),
                         (".419230 .147286 .176456",".423712 .159115 .164626",
                          ".430582 .169063 .154678",".476903 .195584 .128157",".500000 .323741 0")):
        d=Q(ds)
        lo,hi=Z,I
        for _ in range(50):
            mid=(lo+hi)/2
            l,h=gaps(env,d,mid)
            if l<=h:
                lo=mid
            else:
                hi=mid
        l1,h1=gaps(env,d,lo)
        l2,h2=gaps(env,d,hi)
        assert l1 <= h1 and l2 >= h2
        low,high=max(l1,h2),min(l2,h1)
        for pair in [(lo,low),(hi,high)]:
            checks([*pair,loss-pair[1]],target)
        if d==0:
            assert Q(".419229993")<lo<hi<Q(".419229995")
            assert Q(".14728561033")<low<=high<Q(".14728561035")
            check(loss-low,".176455579")
            assert max(gaps(env,d,Q(".41923")))-low<Q(1,10**7)
        print("report",ds,render([lo,low,loss-low]))
    cut=Q(".41923")
    check(informed(env,cut),".676562230")
    for l,u,prices in [(Z,cut,".206119 .193596"),(cut,I,".168939 .162631")]:
        r,m,x,p,a,b=solve(env,env,l,u)
        print("answer",render([l,u,r,m,p]),a,b)
        checks([r,min(value(x,l),value(x,u))],".147286 .529277")
        for s in (l,u):
            checks(draw(x,s),groups.pop(0))
        local=frontier(ALL,"H")
        checks([solve(local,ref,l,u)[0] for ref in (env,local)],prices)
        if l==0:
            checks([m,p],".119891033 .218757")
            check(solve(frontier(ALL,"either"),env,l,u)[0],".181831")
        else:
            checks([m,p],".742516265 .183773")
            assert solve(frontier(ALL,"A"),env,l,u)[0]==r
    # Counterfactual permission to randomize whether to commission the audit.
    # Regret is convex separately on both halves. Endpoints bind at p=1/4.
    p=Q(1,4)
    assert informed(env,H)<1-p
    alternative=max(informed(env,s)-(1-p)*value(row,s)-p*abs(2*s-1)+p*FEE
                    for s in (Z,H,I))
    assert alternative==(1-p)*loss+p*FEE<loss
    print("mixed purchase, fee .20",render([alternative]))
    checks(private_design(env,Z,[(0,5),(0,6),(0,8),(1,8),(1,9),(2,9)],
                          [(0,7),(0,8),(1,8),(1,9)]),".093044708 1.000000000")
    checks(private_design(env,FEE,[(0,7),(0,8),(0,9),(3,3),(4,4)],
                          [(0,7),(0,8),(0,9)]),".273291062 .524511533")
    print("Section 11 independent checks passed.")

if __name__=="__main__":
    main()
