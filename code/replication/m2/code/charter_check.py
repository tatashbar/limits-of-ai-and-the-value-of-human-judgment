#!/usr/bin/env python3
"""Independent exact charter check, Python 3.9+ standard library only.

Run python3 -B charter_check.py to print JSON. All numbers are rational.
The time and test budgets are two. A pilot may be proposed once. A published
charter is observed *before* the vote. Its independent Bernoulli commitment is
resolved *after* the pilot record. Displayed pilot branches are conditional
on the discretionary draw. With the complementary probability z send R now.
A named pilot with z=1 therefore has no discretionary history to display.

This script uses prior-weighted scalar trees and recursively checks their
intersections, independently of enumerating contingent-vector products.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from dataclasses import dataclass
import json

ZERO, ONE, HALF = Q(0), Q(1), Q(1,2)
D, CLOCK, U = Q(3,4), Q(24,25), Q(17,20)
WORLD = (0,1)  # minus, plus
CELLS = (((33,7),(26,9),(11,14)),((65,5),(4,4),(1,21)))
FAV = {'A':(Q(3,8),HALF),'H':(Q(19,50),Q(31,50))}
COST = {'A':Q(1,100),'H':Q(1,20),'P':Q(2,25),'W':ZERO}

def vote(g,b,z):
    p = Q(g,g+b)
    utilities = (2*p-Q(7,5)+z/4,p-Q(9,20),ZERO)
    return 'AMN'[utilities.index(max(utilities))]

def thresholds():
    cut = {ZERO}
    for cells in CELLS:
        for g,b in cells:
            p=Q(g,g+b)
            # The outside competitor to A is max{M,N}, independent of z.
            critical=4*(max(p-Q(9,20),ZERO)+Q(7,5)-2*p)
            if 0<=critical<=1:
                assert vote(g,b,critical)=='A'
                cut.add(critical)
    ans=tuple(sorted(cut))
    assert ans==(ZERO,Q(3,35),HALF,Q(29,35))
    return ans

CHARTERS=thresholds()

@lru_cache(None)
def field(t,z):
    """Unconditional first public outcomes and conditional resolution of U."""
    a_good=a_bad=m=n=ZERO
    v=''
    for g,b in CELLS[t]:
        choice=vote(g,b,z)
        v+=choice
        if choice=='A':
            a_good+=Q(g,100)
            a_bad+=Q(b,100)
        elif choice=='M':
            m+=Q(g+b,100)
        else:
            n+=Q(g+b,100)
    entries={'M':(m,Q(9,10)), 'N':(n,Q(4,5)),
             'failure':((a_good+a_bad)*(1-D), Q(13,20))}
    # With one-half delay, late good/bad masses equal the immediate masses.
    late={}
    for k,share,rate,trust in [('G',a_good,Q(4,5),ONE),('B',a_bad,Q(2,5),HALF)]:
        now=share*D*rate*HALF
        entries[k]=(now,trust)
        late[k]=now
    pending=D*(a_good+a_bad)-sum(late.values())
    entries['U']=(pending,U)
    late['lost']=pending-sum(late.values())
    # Unreachable U branches may be filled with any counterfactual law.
    late=({k:x/pending for k,x in late.items()} if pending else
          {'G':ZERO,'B':ZERO,'lost':ONE})
    assert sum(x for x,k in entries.values())==1 and sum(late.values())==1
    return v,entries,late,D*(a_good-2*a_bad)/5

def choices(a,z,due):
    if a=='P':
        assert due is None
        for o,(x,t) in field(0,z)[1].items():
            y,t2=field(1,z)[1][o]
            assert t==t2
            if x+y:
                yield o,(x,y),t,z if o=='U' else None
        return
    if a=='W':
        assert due is not None
        test=[('',(ONE,ONE))]
    else:
        test=[('+',FAV[a]),('-',tuple(1-x for x in FAV[a]))]
    past=[('',(ONE,ONE),ONE)]
    if due is not None:
        past=[(o,tuple(field(t,due)[2][o] for t in WORLD),scale)
              for o,scale in [('G',1/U),('B',HALF/U),('lost',ONE)]]
    for (s,x),(r,y,t) in product(test,past):
        yield '/'.join(c for c in (s,r) if c),tuple(i*j for i,j in zip(x,y)),t,None

@dataclass(frozen=True)
class Plan:
    val: tuple
    action: str
    children: tuple=()
    @property
    def slope(self): return self.val[1]-self.val[0]
    def score(self,p): return self.val[0]+p*self.slope
    def show(self):
        if not self.children: return self.action
        return {'action':self.action, 'after':{r:a.show() for r,a in self.children}}
    def summary(self): return {'payoff':self.val,'policy':self.show()}

@lru_cache(None)
def query(menu,p,side,h=2,b=2,k=ONE,pilot_ok=True,due=None):
    """Return one Bayes plan. Break ties by signed slope where relevant."""
    candidates=[Plan((-k,k),'R'),Plan((k,-k),'F'),Plan((ZERO,ZERO),'O')]
    tests=[]
    if h>0 and b:
        tests.extend([('A',ZERO),('H',ZERO)])
        if pilot_ok: tests.extend(('P',z) for z in menu)
    if h>0 and due is not None: tests.append(('W',ZERO))
    for a,z in tests:
        pay=[-COST[a]+(field(t,z)[3] if a=='P' else ZERO) for t in WORLD]
        mass=[ZERO,ZERO]
        branches=[]
        for o,w,tr,new_due in choices(a,z,due):
            x,y=(1-p)*w[0],p*w[1]
            # If the event has no weight at this endpoint, extend by the
            # other world's optimum. Neither public path requires type access.
            pp=y/(x+y) if x+y else (ONE if w[1] else ZERO)
            knew=k*CLOCK*tr
            if z<1:
                child=query(menu,pp,side,h-1,b-int(a!='W'),knew,
                            pilot_ok and a!='P',new_due)
                branches.append((o,child))
                disc=child.val
            else:
                disc=(ZERO,ZERO)
            for t in WORLD:
                mass[t]+=w[t]
                pay[t]+=w[t]*(z*(-knew,knew)[t]+(1-z)*disc[t])
        assert mass==[ONE,ONE]
        candidates.append(Plan(tuple(pay),a if a!='P' else 'P@'+str(z),tuple(branches)))
    return max(candidates,key=lambda j:(j.score(p),side*j.slope))

def cross(l,r):
    assert l.slope<r.slope
    return (l.val[0]-r.val[0])/(r.slope-l.slope)

def pieces(menu,l,r):
    if l.val==r.val:return [l]
    p=cross(l,r)
    ml,mr=query(menu,p,-1),query(menu,p,1)
    assert l.score(p)==r.score(p)<=ml.score(p)==mr.score(p)
    if l.score(p)==ml.score(p): return [l,r]
    assert l.slope<ml.slope<=mr.slope<r.slope
    return pieces(menu,l,ml)+pieces(menu,mr,r)[int(ml.val==mr.val):]

def solve(menu):
    l,r=query(menu,ZERO,1),query(menu,ONE,-1)
    informed=l.val[0],r.val[1]
    lines=pieces(menu,l,r)
    cut=[ZERO]+[cross(a,b) for a,b in zip(lines,lines[1:])]+[ONE]
    for x,y,j in zip(cut,cut[1:],lines):
        assert x<y and query(menu,(x+y)/2,+1).val==j.val
    def loss(p):return (1-p)*informed[0]+p*informed[1]-query(menu,p,+1).score(p)
    p=max(cut,key=loss)
    L,R=query(menu,p,-1),query(menu,p,+1)
    target=informed[1]-informed[0]
    assert L.slope<=target<=R.slope
    weight=((R.slope-target)/(R.slope-L.slope) if L.slope<R.slope else ONE)
    mix=tuple(weight*L.val[t]+(1-weight)*R.val[t] for t in WORLD)
    regret=tuple(informed[t]-mix[t] for t in WORLD)
    assert 0<=weight<=1 and regret[0]==regret[1]==loss(p)
    bayes=query(menu,HALF,1)
    return {'informed':informed,'bayes_value':bayes.score(HALF),'bayes':bayes.summary(),
            'least_favorable_plus':p,'left':L.summary(),'right':R.summary(),
            'probability_left':weight,'payoff':mix,'regret':regret,'lower_bound':loss(p),
            'open_intervals':[{'prior':(x,y),'action':j.action,'payoff':j.val}
                              for x,y,j in zip(cut,cut[1:],lines)]}

def check():
    result={'worlds':['minus','plus'],'signal_order':['S','I','L'],
            'vote_maps':{str(z):[field(t,z)[0] for t in WORLD] for z in CHARTERS+(ONE,)},
            'all_charters':solve(CHARTERS),'public_endpoints':solve((ZERO,ONE)),
            'no_pilot':solve(()),
            'single_charter':{str(z):solve((z,)) for z in CHARTERS+(ONE,)}}
    # Add interior points of the voting regions; the frontier must not improve.
    interior=tuple((x+y)/2 for x,y in zip(CHARTERS,CHARTERS[1:]+(ONE,)))
    extended=solve(CHARTERS+interior+(ONE,))
    assert extended['open_intervals']==result['all_charters']['open_intervals']
    return result

if __name__=='__main__':
    print(json.dumps(check(),default=str,indent=2))
