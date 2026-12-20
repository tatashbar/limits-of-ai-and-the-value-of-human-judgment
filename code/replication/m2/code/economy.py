"""Institutional primitives. All pairs are ordered (minus, plus)."""
from dataclasses import dataclass
from fractions import Fraction as Q
from typing import NamedTuple
from functools import lru_cache

def pair(x): return (Q(x),Q(x))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,b):return tuple(x*y for x,y in zip(a,b))
def scale(a,s):return tuple(x*s for x in a)
def comp(a):return tuple(1-x for x in a)
def p100(a,b):return (Q(a,100),Q(b,100))
def mean(a,p):return (1-p)*a[0]+p*a[1]
def posterior(prob,p):
    den=mean(prob,p)
    return p*prob[1]/den if den else None

# Row (good mass, bad mass), per 100. Signals S, I, L.
SIGNALS=(((33,7),(26,9),(11,14)),((65,5),(4,4),(1,21)))
# Historical tables of Section 3, ordered R execution, failed approval, refusal. Rows C=1, C=0.
LOG=(((30,15,25),(10,5,15)),((30,20,20),(10,0,20)))

@dataclass(frozen=True)
class Params:
    horizon:int=2
    budget:int=2
    pilots:int=1
    delivery:Q=Q(3,4)
    clock:Q=Q(24,25)
    pilot_fee:Q=Q(2,25)
    audit_fee:Q=Q(1,100)
    review_fee:Q=Q(1,20)
    delay:Q=Q(1,2)
    reporting_good:Q=Q(4,5)
    reporting_bad:Q=Q(2,5)
    review_accuracy:Q=Q(31,50)
    scale:Q=Q(1,5)
    toll:Q=Q(0)
    bias:Q=Q(0)
    allow_audit:bool=True
    allow_review:bool=True
    trust:bool=True

    def __post_init__(self):
        assert self.horizon>=0 and self.budget>=0 and self.pilots in (0,1)
        assert all(0<=v<=1 for v in (self.delivery,self.clock,self.delay,
                        self.reporting_good,self.reporting_bad,self.review_accuracy))
        assert min(self.pilot_fee,self.audit_fee,self.review_fee,self.scale,self.toll)>=0

class State(NamedTuple):
    h:int
    b:int
    pilot:int
    k:Q
    pending:bool=False

def initial(c): return State(c.horizon,c.budget,c.pilots,Q(1))
def stops(c,s):
    return dict(F=(s.k-c.toll,-s.k-c.toll),O=pair(0),R=(-s.k-c.toll,s.k-c.toll))

def political_action(g,b,bias):
    p=Q(g,g+b)
    vals=(2*p-Q(6,5)+bias,p-Q(9,20),Q(0))
    return 'AMN'[vals.index(max(vals))]

@lru_cache(None)
def vote(bias):
    rows=[]
    for table in SIGNALS:
        vals=[0,0,0,0]
        for g,b in table:
            a=political_action(g,b,bias)
            if a=='A':
                vals[0]+=g; vals[1]+=b
            else:vals[2 if a=='M' else 3]+=g+b
        assert sum(vals)==100
        rows.append(vals)
    return tuple(p100(*col) for col in zip(*rows))

@lru_cache(None)
def pilot(c):
    g,b,m,r=vote(c.bias)
    d=c.delivery
    gain=add(scale(add(g,scale(b,-2)),c.scale*d),pair(-c.pilot_fee))
    delivered=[scale(g,d),scale(b,d)]
    rates=(c.reporting_good,c.reporting_bad)
    now=[scale(a,t*(1-c.delay)) for a,t in zip(delivered,rates)]
    later=[scale(a,t*c.delay) for a,t in zip(delivered,rates)]
    never=add(*(scale(a,1-t) for a,t in zip(delivered,rates)))
    missing=add(add(*later),never)
    raw={'M':(m,Q(9,10)),'N':(r,Q(4,5)),
         'X':(scale(add(g,b),1-d),Q(13,20)),
         'G':(now[0],Q(1)),'B':(now[1],Q(1,2)),'U':(missing,Q(17,20))}
    due={}
    for code,prob,k in [('g',later[0],Q(20,17)),('b',later[1],Q(10,17)),('u',never,Q(1))]:
        v=tuple(z/den if den else Q(code=='u') for z,den in zip(prob,missing))
        due[code]=(v,k)
    assert all(sum(v[0][j] for v in raw.values())==1 for j in (0,1))
    assert all(sum(v[0][j] for v in due.values())==1 for j in (0,1))
    return gain,raw,due

def experiments(c,s):
    if not s.h: return {}
    menu={}
    if s.b:
        if c.allow_audit:
            a=tuple(Q(row[1][2],row[0][2]+row[1][2]) for row in LOG)
            menu['A']=(pair(-c.audit_fee),{'a+':(a,1),'a-':(comp(a),1)})
        if c.allow_review:
            w=(1-c.review_accuracy,c.review_accuracy)
            menu['H']=(pair(-c.review_fee),{'h+':(w,1),'h-':(comp(w),1)})
        if s.pilot:menu['P']=pilot(c)[:2]
    if s.pending:menu['W']=(pair(0),{'wait':(pair(1),1)})
    due=pilot(c)[2] if s.pending else {'':(pair(1),1)}
    res={}
    for act,(gain,news) in menu.items():
        branches=[]
        for code,(pr,factor) in news.items():
            for tail,(p2,fac2) in due.items():
                z=mul(pr,p2)
                if not any(z):continue
                k=s.k*c.clock*(factor*fac2 if c.trust else 1)
                sn=State(s.h-1,s.b-(act!='W'),s.pilot-(act=='P'),k,code=='U')
                assert min(sn.h,sn.b,sn.pilot,sn.k)>=0 and sn.k<=1
                branches.append((code+('/'+tail if tail else ''),z,sn))
        assert all(sum(v[j] for _,v,_ in branches)==1 for j in (0,1))
        res[act]=(gain,branches)
    return res
