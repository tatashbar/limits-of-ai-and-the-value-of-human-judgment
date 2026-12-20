#!/usr/bin/env python3
"""Independent check of the Section 5 base case with two test dates.

Run with Python 3.9+ and no external packages. Exact rational calculations.
The algorithm queries a scalar, prior-weighted decision tree and discovers the
open-interval pieces of its value function by testing intersections of known
supporting lines. It does not enumerate the vector cross-products of policies.
At any breakpoint, either adjacent plan works for the Bayes problem. Tied
plans optimal only on a set of length zero need not be listed.
"""
import json
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

ZERO, ONE = Q(0), Q(1)
CLOCK = Q(24,25)
DELIVERY = Q(3,4)
LAG = Q(1,2)
GOOD = (Q(33,100),Q(65,100))
BAD = (Q(7,100),Q(5,100))
REPORT_G, REPORT_B = Q(4,5), Q(2,5)
PENDING = Q(17,20)
A = (Q(3,8),Q(1,2))
H = (Q(19,50),Q(31,50))
COST = {'A':Q(1,100),'H':Q(1,20),'P':Q(2,25),'W':ZERO}
WORLD = (0,1)  # in order minus, plus

def pilot(t):
    """A disjoint elementary event list, collapsing later for observation."""
    g, b, d = GOOD[t], BAD[t], DELIVERY
    yield 'M','', (Q(35,100),Q(8,100))[t], Q(9,10), ZERO
    yield 'N','', (Q(25,100),Q(22,100))[t], Q(4,5), ZERO
    yield 'failure','',(1-d)*(g+b),Q(13,20), ZERO
    for label,mass,rate,trust,payoff in [('G',g,REPORT_G,ONE,Q(1,5)),
                                         ('B',b,REPORT_B,Q(1,2),Q(-2,5))]:
        yield label,'', d*mass*rate*(1-LAG),trust,payoff
        yield 'U',label,d*mass*rate*LAG,PENDING,payoff
        yield 'U','lost',d*mass*(1-rate),PENDING,payoff

def make_pilot(t):
    first, later, total = {}, {}, ZERO
    for o,r,w,k,val in pilot(t):
        total += w*val
        assert first.get(o,(ZERO,k))[1] == k
        first[o] = (first.get(o,(ZERO,k))[0]+w,k)
        if r:
            later[r] = later.get(r,ZERO)+w
    assert sum(w for w,k in first.values()) == 1
    denom = first['U'][0]
    assert sum(later.values()) == denom
    assert total == Q(1,5)*DELIVERY*(GOOD[t]-2*BAD[t])
    return first,{o:w/denom for o,w in later.items()},total

TABLE = [make_pilot(t) for t in WORLD]

@dataclass(frozen=True)
class Node:
    val: tuple
    action: str
    links: tuple = ()

    @property
    def slope(self):
        return self.val[1]-self.val[0]

    def value(self,p):
        return self.val[0]+p*self.slope

    def display(self):
        if not self.links:
            return self.action
        return {'action':self.action, 'after':{o:v.display() for o,v in self.links}}

    def full(self):
        return {'payoff':self.val, 'policy':self.display()}

def transitions(action,pending):
    """Yield public observation, two likelihoods, trust, pending-next flag."""
    if action == 'P':
        assert not pending
        for o,(w,k) in TABLE[0][0].items():
            w1,k1 = TABLE[1][0][o]
            assert k == k1
            yield o,(w,w1),k,o == 'U'
        return
    if action in ('A','H'):
        f = A if action=='A' else H
        tests = [('+',f),('-',tuple(1-d for d in f))]
    else:
        assert action == 'W' and pending
        tests = [('',(ONE,ONE))]
    old = [('',(ONE,ONE),ONE)]
    if pending:
        old = [(o,tuple(TABLE[t][1][o] for t in WORLD),scale)
               for o,scale in [('G',1/PENDING),('B',Q(1,2)/PENDING),('lost',ONE)]]
    for (x,wa),(y,wb,k) in product(tests,old):
        yield '/'.join(z for z in (x,y) if z),tuple(a*b for a,b in zip(wa,wb)),k,False

@lru_cache(None)
def oracle(p,side,h=2,b=2,k=ONE,access=True,pending=False):
    """Bayes oracle. On ties use the smallest (-1) or largest (+1) slope."""
    assert ZERO <= p <= ONE and side in (-1,1)
    choices = [Node((-k,k),'R'),Node((k,-k),'F'),Node((ZERO,ZERO),'O')]
    acts = []
    if h > 0:
        if b > 0:
            acts.extend(('A','H'))
            if access: acts.append('P')
        if pending: acts.append('W')
    for a in acts:
        u = [(TABLE[t][2] if a=='P' else ZERO)-COST[a] for t in WORLD]
        links = []
        checked = [ZERO,ZERO]
        for record,w,scale,carry in transitions(a,pending):
            joint = ((1-p)*w[0],p*w[1])
            child = oracle(joint[1]/sum(joint),side,h-1,b-int(a!='W'),k*CLOCK*scale,
                           access and a!='P',carry)
            links.append((record,child))
            for t in WORLD:
                checked[t] += w[t]
                u[t] += w[t]*child.val[t]
        assert checked == [ONE,ONE]
        choices.append(Node(tuple(u),a,tuple(links)))
    return max(choices,key=lambda x:(x.value(p),side*x.slope))

def cross(l,r):
    assert l.slope < r.slope
    return (l.val[0]-r.val[0])/(r.slope-l.slope)

def enumerate_pieces(l,r):
    """Two optimal lines at two priors. Test for any hidden line between."""
    if l.val == r.val: return [l]
    p = cross(l,r)
    ml,mr = oracle(p,-1),oracle(p,+1)
    assert l.value(p) == r.value(p) <= ml.value(p) == mr.value(p)
    if ml.value(p) == l.value(p):
        return [l,r]
    assert l.slope < ml.slope <= mr.slope < r.slope
    aa = enumerate_pieces(l,ml)
    bb = enumerate_pieces(mr,r)
    return aa+bb[int(ml.val==mr.val):]

def verify():
    left,right = oracle(ZERO,+1),oracle(ONE,-1)
    informed = (left.val[0],right.val[1])
    plans = enumerate_pieces(left,right)
    boundaries = [ZERO]+[cross(l,r) for l,r in zip(plans,plans[1:])]+[ONE]
    pieces=[]
    for i,u in enumerate(plans):
        x,y = boundaries[i:i+2]
        assert x<y
        assert oracle((x+y)/2,+1).val==u.val
        assert oracle(x,+1).value(x)==u.value(x)
        assert oracle(y,-1).value(y)==u.value(y)
        pieces.append(dict(prior=[x,y],**u.full()))
    # Maximize the dual witness over all linear pieces.
    def gap(p):
        return (1-p)*informed[0]+p*informed[1]-oracle(p,-1).value(p)
    critical = max(boundaries,key=gap)
    L,R = oracle(critical,-1),oracle(critical,+1)
    target = informed[1]-informed[0]
    assert L.slope <= target <= R.slope
    weight = (R.slope-target)/(R.slope-L.slope) if L.slope<R.slope else ONE
    mix = tuple(weight*L.val[t]+(1-weight)*R.val[t] for t in WORLD)
    regret = tuple(informed[t]-mix[t] for t in WORLD)
    assert ZERO <= weight <= ONE and max(regret)==min(regret)==gap(critical)
    fair = Q(1,2)
    winner = oracle(fair,+1)
    follow = {}
    for record,(minus,plus),scale,carry in transitions('P',False):
        posterior = plus/(minus+plus)
        k = CLOCK*scale
        continuation = oracle(posterior,+1,1,1,k,False,carry)
        stop = k*abs(2*posterior-1)
        gain = continuation.value(posterior)-stop
        follow[record] = dict(posterior_plus=posterior,capacity=k,
                              stop_now=stop,best_value=stop+gain,
                              action=continuation.action,gain_over_stop=gain,
                              root_contribution=(minus+plus)*gain/2)
    assert follow['U']['gain_over_stop']==Q(232,9375)
    assert len(pieces)==10 and critical==Q(146730983,316418478)
    assert winner.value(fair)==Q(15773507,62500000)
    assert regret[0]==Q(2529229044252793,3296025812500000)
    return {'order':['minus','plus'],'informed':informed,
            'after_P_from_half':follow,
            'P_outcomes':{o:w for o,w,k,z in transitions('P',False)},
            'P_due_conditional_on_U':[row[1] for row in TABLE],
            'P_gross':[row[2] for row in TABLE],
            'bayes_half':dict(value=winner.value(fair),**winner.full()),
            'minimax':{'prior_plus':critical,'bayes_value':L.value(critical),
                       'dual_lower_bound':gap(critical),'achieved_regret':regret,
                       'payoff':mix,'probability_left':weight,
                       'left':L.full(),'right':R.full()},
            'open_intervals':pieces}

if __name__=='__main__':
    print(json.dumps(verify(),indent=2,default=str))
