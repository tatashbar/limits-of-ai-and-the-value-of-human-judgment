#!/usr/bin/env python3
"""Exact independent audit of the direct policy and Appendix B in Paper VIII.

Only the Python standard library is needed. The test inputs and expected values
below are transcribed from the manuscript. No solver or data files are read.
All path weights exclude the prior. The pending event carries a partition of
its *joint* masses, so no conditional ratio or zero denominator enters search.
"""
from fractions import Fraction as Q
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Run without -O to enable all checks.")

def qs(row):
    return tuple(map(Q, row.split()))

def rounded(x, shown):
    digits = len(shown.partition('.')[2])
    assert isinstance(x,(int,Q)), x
    if not digits:
        assert x==Q(shown), (x,shown)
    assert round(x, digits) == Q(shown), (x, shown)

def add(*vectors):
    return tuple(map(sum, zip(*vectors)))

def by(x, y):
    return x[0]*y[0], x[1]*y[1]

def times(c, x):
    return c*x[0], c*x[1]

def mix(p, left, right):
    return add(times(1-p, left), times(p, right))

def slope(x):
    return x[1]-x[0]

def value(p, x):
    return x[0]+p*slope(x)

H, ONE = Q(1,2), (Q(1), Q(1))
SIGNALS = (((33,7),(26,9),(11,14)), ((65,5),(4,4),(1,21)))
TRUST = dict(zip('MNXGBU',qs('.9 .8 .65 1 .5 .85')))
COST = {'D':Q('.01'), 'L':Q('.05'), 'W':Q(0)}
PLAIN = (('P',0,0,False),)
PUBLIC = (('H',0,0,True),)
JOINT = PLAIN+PUBLIC

def vote(g,b,sigma,reverse=False):
    # Comparisons use raw masses, without dividing by g+b.
    z = g+b
    u = {'A':2*g+(sigma-Q('1.2'))*z, 'M':g-Q('.45')*z, 'N':0}
    return max('MNA' if reverse else 'AMN', key=u.get)

@lru_cache(None)
def law(sigma=0, public=False, d=Q('.75'), late=H, rg=Q('.8'), rb=Q('.4'),
        r=Q('.8'), reverse=False):
    """Integrate the latent cohort, execution and release event jointly."""
    paths, income, maps = {}, [], []
    for t,rows in enumerate(SIGNALS):
        def emit(obs, mass, due=''):
            if mass:
                paths.setdefault((obs,flag),{}).setdefault(due,[0,0])[t] += mass
        gross, votes = 0, ''
        for g,b in rows:
            for flag in ((1,0) if public else (None,)):
                x,y = (Q(g,100),Q(b,100))
                if public:
                    x,y = by((x,y),(r,1-r) if flag else (1-r,r))
                act = vote(x,y,sigma,reverse)
                votes += act
                if act != 'A':
                    emit(act,x+y)
                    continue
                for mass,good,verify,net in ((x,'G',rg,1),(y,'B',rb,-2)):
                    gross += d*mass*net/5
                    emit('X',(1-d)*mass)
                    emit(good,d*mass*verify*(1-late))
                    emit('U',d*mass*verify*late,good)
                    emit('U',d*mass*(1-verify),'U')
        maps.append(votes)
        income.append(gross)
    assert add(*(v for cell in paths.values() for v in cell.values())) == ONE
    return paths,tuple(income),tuple(maps)

def best(menu,p,side=1):
    return max(menu, key=lambda a:(value(p,menu[a][0]),side*slope(menu[a][0])))

def evaluate(p=H, side=1, menu=PLAIN, h=2, b=2, tests='DL', clock=Q('.96'),
             fee=Q('.08'), toll=0, accuracy=Q('.62'), local_fee=COST['L'], trust=True, **kernel):
    """At every public information set, maximize over feasible action trees.

    Entries are (world contributions, children). A child carries all feasible
    actions and its weight in each world, even when one world is ruled out.
    """
    def factor(o):
        return TRUST[o] if trust else Q(1)
    def node(x,k,h,b,pilots,due=None):
        R = by(x,(-k-toll,k-toll))
        actions = {'O':((0,0),{}),'F':(by(x,(k-toll,-k-toll)),{}),'R':(R,{})}
        if not h:
            return actions
        def branch(key, mass, capacity, vouchers, pilots, pending=None):
            options = node(mass,capacity,h-1,vouchers,pilots,pending)
            children[key] = options,mass,capacity
            return options[best(options,p,side)][0]
        for test in (tests if b else '')+('W' if due else ''):
            children = {}
            v = times(-local_fee if test=='L' else -COST[test],x)
            pos = (Q(15,40),Q(20,40)) if test=='D' else (1-accuracy,accuracy)
            readings = {'+':pos,'-':tuple(1-a for a in pos)} if test!='W' else {'':ONE}
            for reading,weight in readings.items():
                for release,mass in (due or {'':x}).items():
                    share = k*clock*(factor(release)/factor('U') if release else 1)
                    v = add(v,branch(reading+release,by(weight,mass),share,b-(test!='W'),pilots))
            actions[test] = v,children
        if b:
            for label,sigma,z,public in pilots:
                assert not due
                paths,income,_ = law(sigma,public,**kernel)
                children = {}
                v = by(x,add(income,(-fee,-fee)))
                for (o,flag),parts in paths.items():
                    pending = {a:by(x,vv) for a,vv in parts.items()}
                    mass = add(*pending.values())
                    k1 = k*clock*factor(o)
                    disc = branch(o if flag is None else o+str(flag),mass,k1,b-1,(),
                                  pending if o=='U' else None)
                    forced = by(mass,(-k1-toll,k1-toll))
                    v = add(v,mix(z,disc,forced))
                actions[label] = v,children
        return actions
    return node(ONE,Q(1),h,b,menu)

def winner(p=H,side=1,**config):
    options = evaluate(p,side,**config)
    a = best(options,p,side)
    return a,options[a][0]

def guarantee(**config):
    """Find a supporting pair at an interior gap maximum by line intersection."""
    l,r = winner(Q(0),**config)[1],winner(Q(1),-1,**config)[1]
    bound = l[0],r[1]
    target = slope(bound)
    for _ in range(100):
        if slope(l)==slope(r):
            assert l==r==bound
            return H,Q(1),Q(0)
        p = (l[0]-r[0])/(slope(r)-slope(l))
        assert 0<=p<=1
        m = winner(p,**config)[1]
        if slope(m)==target:
            return p,Q(1),bound[0]-m[0]
        if value(p,m)==value(p,l):
            w = (slope(r)-target)/(slope(r)-slope(l))
            assert 0<=w<=1
            v = mix(w,r,l)
            assert bound[0]-v[0]==bound[1]-v[1]==value(p,bound)-value(p,m)
            return p,w,bound[0]-v[0]
        if slope(m)<target:
            l = m
        else:
            r = m
    raise AssertionError('support search failed')

def controls():
    for i,(cells,eligible) in enumerate(((((30,10),(15,5),(25,15)),15),
                                         (((30,10),(20,0),(20,20)),5))):
        (a,b),(u,v),(f,g) = cells
        assert Q(a+u,a+b+u+v)>Q('.70')>Q(f,f+g)
        assert Q(30-eligible,100-eligible)<Q('.70')
        r = Q(a-2*b+g-f-5,5)
        assert r==(-1,1)[i]==-Q(eligible-10,5)
        def planner(table,cost):
            return Q(sum(max(x-2*y,y-x,0) for x,y in table)-cost,5)
        returns = planner(cells,5),planner(((0,eligible),(70,30-eligible)),10)
        assert returns==((2,9),(5,3))[i] and max(returns)*Q('.04')>=Q('.2')
    # Cost of each attempt is paid on paths reaching that attempt.
    for p in (Q(0),H,Q(1)):
        d,c = qs('.8 .07')
        results = []
        for k in range(4):
            tail = (1-p)**k
            v = tail*(d**k/2-k*c)
            for j in range(1,k+1):
                v += p*(1-p)**(j-1)*(d**j-j*c)
            if k:
                assert v-results[-1]==(1-p)**(k-1)*(d**(k-1)*(d*(1+p)-1)/2-c)
            results.append(v)
        if p==H:
            assert tuple(results)==qs('.5 .53 .535 .5335')
    print('PASS  Terminal record incentives, command planner and paid revelation limits')

def direct():
    root = evaluate()
    assert tuple(value(H,root[a][0]) for a in 'ODLP')==qs('0 .219608160 .2156456928 .252376112')
    pilot = root['P'][1]
    gains = {}
    for row in (
        'M 8/43 .864 .54251 .51081 .47081 F',
        'N 22/47 .768 .04902 .08804 .12695 L',
        'X 7/11 .624 .17018 .15337 .11337 R',
        'G 65/98 .960 .31347 .29093 .25093 R',
        'B 5/12 .480 .08000 .06680 .06059 F',
        'U 215/342 .816 .20996 .22471 .20001 W'):
        o,prob,k,stop,audit,local,choice = row.split()
        opts,x,share = pilot[o]
        assert x[1]/sum(x)==Q(prob) and share==Q(k)
        assert best(opts,H)==choice
        mass = value(H,x)
        for a,num in zip(('R' if x[1]>x[0] else 'F','D','L'),(stop,audit,local)):
            rounded(value(H,opts[a][0])/mass,num)
        now = max(value(H,opts[a][0]) for a in 'RFO')
        gains[o] = value(H,opts[choice][0])-now
        if o=='U':
            wait = value(H,opts['W'][0])
            rounded(wait/mass,'.23471')
            assert now*Q('.96')/wait==Q(748,871) and (wait-now)/mass==Q(232,9375)
            for y,post in zip('GBU',qs('65/98 5/12 40/67')):
                _,part,_ = opts['W'][1][y]
                assert part[1]/sum(part)==post
            for test in 'DL':
                for y in 'GBU':
                    assert add(*(opts[test][1][r+y][1] for r in '+-'))==opts['W'][1][y][1]
    assert (gains['U'],gains['N'])==qs('.00634752 .018312592')
    # Convexity of the optimum and attainment of the same vector at both
    # endpoints certify every point of each closed prior interval.
    nodes = qs('0 126973697/369458752 475/1157 133/288 146730983/316418478 '
               '183491/352426 7/12 6991775/11399013 236509/367574 4605569/6608624 1')
    pairs = ['1 -1','.5936841696 -.224047824','.4536009696 -.02291784',
             '.4499237856 -.0186324','-.01961536 .524367584','-.024019144 .528422024',
             '-.033695944 .535334024','-.257432744 .67636564','-.26310896 .6795112','-1 1']
    for l,u,a,pair in zip(nodes,nodes[1:],'FLLLPPPPPR',pairs):
        assert winner(l)==winner(u,-1)==(a,qs(pair))
    assert guarantee()==(nodes[4],Q(28332445,52736413),Q(2529229044252793,3296025812500000))
    # Rebuild the specified diagnostic-first plan at the least favorable prior.
    p = nodes[4]
    ch = evaluate(p,-1)['L'][1]
    assert best(ch['-'][0],p,-1)=='F' and best(ch['+'][0],p,-1)=='P'
    for o,(opts,_,_) in ch['+'][0]['P'][1].items():
        assert best(opts,p,-1)==('F' if o=='M' else 'R')
    print('PASS  Direct tables, pending reports with concurrent tests, 10 intervals and regret')

def voting():
    cuts = sorted(max(Q(6,5)-2*Q(g,g+b), Q(3,4)-Q(g,g+b))
                  for rows in SIGNALS for g,b in rows)
    assert tuple(cuts)==qs('-5/28 -3/40 1/140 1/4 8/25 61/55')
    rows = ['0 0 .03 .02448 -.08 -.05552','0 .70 .70 .58254 -.03875 .54379',
            '.4 .7 .303 .252216 -.0245 .227716','.75 .70 .098 .078492 -.0185 .059992',
            '.75 .78 .0405 .032004 -.0215 .010504','1 .78 .22 .163884 -.03425 .129634',
            '1 1 0 0 -.065 -.065']
    prev = None
    for s,row in zip([Q(-1)]+cuts,rows):
        law0,field,votes = law(s)
        if prev:
            assert law(s,reverse=True)[2]==prev
        prev = votes
        masses = {o:add(*cell.values()) for (o,_),cell in law0.items()}
        approved = add(*(x for o,x in masses.items() if o not in 'MN')) if 'X' in masses else (0,0)
        tv = sum(abs(slope(x)) for x in masses.values())*H
        retained = sum(TRUST[o]*abs(slope(x)) for o,x in masses.items())*H*Q('.96')
        flow = value(H,field)-Q('.08')
        menu = (('P',s,0,False),)
        actual = value(H,evaluate(menu=menu,h=1)['P'][0])
        assert approved+(tv,retained,flow,actual)==qs(row) and actual==flow+retained
    assert all(a==b for cell in law0.values() for a,b in cell.values())
    for h,expected in ((1,'.11'),(2,'.161184')):
        q = evaluate(h=h,menu=menu)
        assert best(q,H)=='L'
        assert tuple(value(H,q[a][0]) for a in 'DL')==(Q(expected),Q('.1804'))
    print('PASS  Seven voting regions, all political ties and universal approval')

def prices():
    # Force each second-date pilot decision, optimizing the other branches.
    def planes(d,c):
        root = evaluate(d=d,fee=c)
        out = {'P':value(H,root['P'][0])}
        for test in 'DL':
            for bits in ('00','01','10','11'):
                v = -COST[test]
                for o,bit in zip('+-',bits):
                    opts = root[test][1][o][0]
                    v += max(value(H,line) for a,(line,_) in opts.items() if (a=='P')==(bit=='1'))
                out[test+bits] = v
        return out
    expected = [
        '.240072592 .12307136 1','.161184 0 0','.1860258 .054207 9/16',
        '.1900286 .05877668 7/16','.2148704 .11298368 1','.1804 0 0',
        '.174299008 .0385469056 1/2','.199513984 .0748422784 1/2','.193412992 .113389184 1']
    coeff = dict(zip('P D00 D01 D10 D11 L00 L01 L10 L11'.split(),map(qs,expected)))
    for d in (0,1,Q(2233815,2772208)):
        for c in (Q(0),Q('.25')):
            got = planes(d,c)
            assert got=={a:x+y*d-c*g for a,(x,y,g) in coeff.items()}
            assert got['D10'] < (7*got['L10']+got['L00'])/8
            assert got['D00']<got['L00'] and got['D01']<got['L10'] and got['L01']<got['L10']
            assert max(got['D11'],got['L11'])<got['P']
        c1 = Q('.059672592')+Q('.12307136')*d
        c2 = Q('.038227968')+Q('.1496845568')*d
        c3 = Q('.081117216')+Q('.0964581632')*d
        for c,(x,y) in zip((c1,c2,c3),(('P','L00'),('L10','L00'),('P','L10'))):
            z = planes(d,c)
            assert z[x]==z[y]
        assert c3>c1>c2 if d==0 else c3<c1<c2 if d==1 else c3==c1==c2
    assert max(planes(1,Q('.185')).values())-Q('.1804')==Q('.0014562624')
    # Optimal histories matter. Even an off-path audit can warrant piloting.
    test = planes(1,Q('.185'))
    assert (test['D10']-test['D00'])*Q(16,7)==Q(334189,21875000)>0
    for d in (Q(2233815,2772208),Q(1)):
        upper = planes(d,Q('.038227968')+Q('.1496845568')*d)
        assert upper['D10']>upper['D00']
    print('PASS  All nine test plans, fee planes, open band and triple tie')

def pledges():
    starts = qs('0 3/35 1/2 29/35')
    credit = lambda z: z/4-Q('.2')
    options = tuple((str(i),credit(z),z,False) for i,z in enumerate(starts))
    pc = Q(5008225,11160987)
    maps = [('MMN','MMN'),('MMN','AMN'),('AMN','AMN'),('AAN','AMN')]
    for i,(a,b) in enumerate(zip(starts,starts[1:]+(Q(1),))):
        assert law(credit(a))[2]==maps[i]==law(credit(b),reverse=True)[2]
        if i:
            assert law(credit(a),reverse=True)[2]==maps[i-1]
        # Test voluntary completion, including the endpoint with z=1.
        z = b if b==1 else (a+b)/2
        assert law(credit(z))==law(credit(a))
        for prior in (H,pc):
            def fixed(t):
                return evaluate(prior,menu=(('P',credit(a),t,False),))['P'][0]
            assert fixed(z)==mix((z-a)/(1-a),fixed(a),fixed(1))
    shown = ('.47191286 .44886608 .06386778 .51534492 .11116606 .01743490 0',
             '.47297771 .44488905 .06383375 .51064091 .05446852 -.05237864 .10254801')
    for p,row in zip((H,pc),shown):
        root = evaluate(p,menu=options)
        for action,n in zip('DL0123F',row.split()):
            rounded(value(p,root[action][0]),n)
        top = value(p,root['1'][0])
        assert all(value(p,v)<top for a,(v,_) in root.items() if a!='1')
        free = value(p,evaluate(p,menu=(('P',credit(starts[1]),0,False),))['P'][0])
        forced = value(p,evaluate(p,menu=(('P',credit(starts[1]),1,False),))['P'][0])
        assert free+(forced-free)*starts[1]==top
        if p==H:
            assert (free,forced-free,top)==qs('.569108192 -.627238192 .5153449184')
        else:
            rounded(forced-free,'-.71876215')
        # A reversed tie at the missing endpoint really drops below the bound.
        assert value(p,winner(p,menu=options,reverse=True)[1])<top
        branch = root['1'][1]
        assert all(branch[o][1][0]==0 for o in 'XGBU')
        after = branch['U'][0]['W'][1]
        expected = sum(m[1]*k for _,m,k in after.values())/(branch['U'][1][1]*Q('.96'))
        assert expected==Q(4812,5375)
        assert best(branch['U'][0],p)=='W' and all(best(m,p)=='R' for m,_,_ in after.values())
    regret = Q(3186009419861,6510575750000)
    w = Q(33447803,119050528)
    assert guarantee(menu=options)==(pc,w,regret)
    for sign,action,numbers in ((-1,'F','.616 .3812039543'),(1,'L','.4694736457 .5612161911')):
        opts = evaluate(pc,sign,options)
        assert best(opts['1'][1]['N'][0],pc,sign)==action
        for x,n in zip(opts['1'][0],numbers.split()):
            rounded(x,n)
    # Every perturbed plan retains the same discretionary lottery and maps.
    # Both payoff coordinates are affine in z, with the same forced endpoint.
    a = starts[1]
    forced = evaluate(pc,menu=(('P',credit(a),1,False),))['P'][0]
    assert forced==qs('-23/25 40187/50000')
    excess = (1-regret-min(forced))/(1-a)
    assert excess==Q(9314296020139,5952526400000)<Q('1.565')
    for z in (a+Q(1,1000),a+Q(1,10**12)):
        men = (('P',credit(z),z,False),)
        approx = mix(w,*(evaluate(pc,j,men,reverse=True)['P'][0] for j in (1,-1)))
        assert approx==mix((z-a)/(1-a),(1-regret,)*2,forced)
        assert 1-min(approx)==regret+excess*(z-a)
    endpoints = (options[0],('Z',credit(Q(1)),Q(1),False))
    assert value(H,winner(menu=endpoints)[1])==Q('.1804')
    assert guarantee(menu=endpoints)[2]==Q('.8196')
    print('PASS  Commitment maps, closure bounds, strict nonattainment and approximating lotteries')

def sensitivities():
    changes = [
        ({},'P .252376 .767357'),
        ({'menu':()},'L .180400 .819600'),
        ({'tests':'L'},'P .252376 .767357'),
        ({'tests':'D'},'P .243234 .776752'),
        ({'h':1},'P .227716 .791596'),
        ({'b':1},'P .234064 .784062'),
        ({'h':3,'b':3},'P .253583 .753598'),
        ({'d':0},'L .180400 .819600'),
        ({'d':Q('.25')},'P .190840 .814317'),
        ({'d':H},'P .221608 .790112'),
        ({'d':1},'P .283144 .745870'),
        ({'fee':0},'P .332376 .695557'),
        ({'fee':Q('.10')},'P .232376 .781917'),
        ({'fee':Q('.20')},'L .180400 .819600'),
        ({'late':0},'P .254885 .762069'),
        ({'late':Q('.25')},'P .253312 .765648'),
        ({'late':Q('.75')},'P .251440 .769017'),
        ({'late':1},'P .250504 .770650'),
        ({'rg':0,'rb':0},'P .237173 .776897'),
        ({'trust':False},'P .292539 .736371'),
        ({'clock':Q('.80')},'P .193207 .824008')]
    for config,row in changes:
        a,b,r = row.split()
        action,v = winner(**config)
        assert action==a
        rounded(value(H,v),b)
        rounded(guarantee(**config)[2],r)
    for late,expected in enumerate(qs('.2844424 .284644')):
        p = Q('.6')
        tree = evaluate(p,h=1,late=late,rg=0)
        assert best(tree,p)=='P' and value(p,tree['P'][0])==expected
        for obs,(options,_,_) in tree['P'][1].items():
            assert best(options,p)==('F' if obs=='M' else 'R')
    print('PASS  All 21 direct sensitivity rows including minimax and reversed delay')

    comparisons = [
        ({},'L .252376 .252179 .253405'),
        ({'h':1},'P .227716 .180400 .227716'),
        ({'b':1},'P .234064 .180400 .234064'),
        ({'tests':'L'},'L .252376 .252179 .253405'),
        ({'tests':'D','menu':()},'D .116375 .116375 .116375'),
        ({'accuracy':H},'P .243234 .214508 .243234'),
        ({'accuracy':1},'L .910000 .910000 .910000'),
        ({'menu':()},'L .180400 .180400 .180400'),
        ({'d':1},'H .283144 .292758 .292758'),
        ({'late':0},'L .254885 .253951 .261827'),
        ({'late':1},'H .250504 .251020 .251020'),
        ({'rg':0,'rb':0},'L .237173 .237873 .244983'),
        ({'trust':False},'L .292539 .305153 .312672'),
        ({'clock':Q('.8')},'P .193207 .180407 .193207'),
        ({'toll':H},'H 0 .049493 .049493'),
        ({'toll':1},'O 0 0 0')]
    for config,row in comparisons:
        a,*nums = row.split()
        for menu,n in zip((PLAIN,PUBLIC,JOINT),nums):
            act,v = winner(**dict({'menu':menu},**config))
            rounded(value(H,v),n)
        assert act==a
    s = Q('.62')
    for shared,n in zip((0,H,1),('.325478','.288829','.253405')):
        acc = shared*s+(1-shared)*(s**3+3*s*s*(1-s))
        x,y,z = (value(H,winner(menu=m,accuracy=acc)[1]) for m in (PLAIN,PUBLIC,JOINT))
        rounded(z,n)
        assert (z>max(x,y))==(shared==1)
    for m in PLAIN,PUBLIC,JOINT:
        auto = tuple((lab,2,z,pub) for lab,_,z,pub in m)
        assert value(H,winner(menu=auto,d=1)[1])==Q('.1804')
        assert value(H,winner(menu=m,accuracy=1,clock=1,local_fee=0)[1])==1
    print('PASS  All 16 office sensitivity rows, shared errors and automatic implementation')

if __name__=='__main__':
    controls()
    direct()
    voting()
    prices()
    pledges()
    sensitivities()
