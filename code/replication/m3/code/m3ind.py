"""Independent exact scalar verification of the review procedures, no external dependencies.

Every branch carries joint prior mass on (world, next report). The code
never forms posterior-weighted payoff vectors or an upper envelope. A public
record conceals the pending report until another date is spent. This matters
when an immediate reviewer flag predicts the contents of a late report.
"""
from fractions import Fraction as Q
from collections import defaultdict
from functools import lru_cache
import json

TYPES = (((33,7),(26,9),(11,14)), ((65,5),(4,4),(1,21)))
HALF = Q(1,2)
CLOCK = Q(24,25)
FEE = {'A':Q(1,100),'H':Q(1,20),'W':Q(0),'P':Q(2,25)}
TESTS = {'A':(Q(3,8),HALF), 'H':(Q(19,50),Q(31,50)), 'W':(1,1)}
FACTOR = dict(M=Q(9,10),N=Q(4,5),G=1,B=HALF,X=Q(13,20),U=Q(17,20))
RESOLUTION = {'':1,'lost':1,'G':Q(20,17),'B':Q(10,17),'y0':1,'y1':1}
MODES = ('plain','private','public','binding','refusal','late')
GRID = tuple(map(Q,('.5','.6','.7','.8','.9','1')))


@lru_cache(None)
def atoms(mode,r,t,vote_at):
    """Joint elementary events. Each tuple is (record, due, mass, gain)."""
    assert mode in MODES and HALF<=r<=1
    out = []
    for good,bad in TYPES[t]:
        for y in (0,1):
            a = good*(r if y else 1-r)
            b = bad*((1-r) if y else r)
            g = good*(vote_at if y else 1-vote_at)
            l = bad*((1-vote_at) if y else vote_at)
            p = g/(g+l) if mode in ('public','binding') else Q(good,good+bad)
            # Political payoffs imply approval at 3/4, amendment at 9/20.
            vote = 'A' if p>=Q(3,4) else ('M' if p>=Q(9,20) else 'N')
            if mode=='binding' and y==0:
                vote = 'N'
            flag = 'y'+str(y)
            reveal = mode in ('private','public','binding') or (
                     mode=='refusal' and vote=='N')
            suffix = ':'+flag if reveal else ''
            if vote!='A':
                later = flag if mode=='late' and vote=='N' else ''
                out.append((vote+suffix,later,(a+b)/100,Q(0)))
                continue
            out.append(('X'+suffix,'',(a+b)/400,Q(0)))
            for label,mass,reported,gain in [('G',a,Q(4,5),Q(1,5)),
                                              ('B',b,Q(2,5),Q(-2,5))]:
                prob = 3*mass/400
                out.append((label+suffix,'',prob*reported/2,gain))
                out.append(('U'+suffix,label,prob*reported/2,gain))
                out.append(('U'+suffix,'lost',prob*(1-reported),gain))
    assert sum(v[2] for v in out)==1
    return tuple(v for v in out if v[2])


def solve(mode,r,prior=HALF,dates=2,budget=2,extra_fee=Q(0),optional=False, vote_at=None):
    """One reviewed procedure on every pilot. If optional, allow plain too.

    Unnormalized values are returned by the inner tree. A scalar maximum
    is taken separately at each information set. Ties may have multiple
    optimal policies. The full root menu records all maximizing actions.
    Pass vote_at only to calculate a one-sided limit at a voting threshold.
    The voting map is then frozen at a point in the adjacent open cell.
    """
    assert mode in MODES
    vote_at = r if vote_at is None else vote_at
    assert all(isinstance(x,(Q,int)) for x in (r,prior,extra_fee))
    assert isinstance(vote_at,(Q,int))
    r,prior,extra_fee,vote_at = map(Q,(r,prior,extra_fee,vote_at))
    assert 0<=prior<=1 and extra_fee>=0
    def tree(joint,k,h,b,unused):
        total = sum(joint.values())
        assert total>0 and 0<=k<=1
        plus = sum(m for (t,_),m in joint.items() if t==1)
        v = k*(2*plus-total)
        options = {'F':-v,'O':Q(0),'R':v}
        policies = {}
        fields = {}
        pending = any(key[1] for key in joint)
        assert all(bool(key[1])==pending for key in joint)
        acts = []
        if h:
            if b:
                acts.extend(['A','H'])
                if unused:
                    acts.append('P')
                    if optional and mode!='plain':
                        acts.append('P0')
            if pending:
                acts.append('W')
        for act in acts:
            news = defaultdict(lambda:defaultdict(Q))
            is_pilot = act in ('P','P0')
            proc = 'plain' if act=='P0' else mode
            fee = FEE['P'] if is_pilot else FEE[act]
            if is_pilot and proc!='plain':
                fee += extra_fee
            flow = -total*fee
            for (t,due),weight in joint.items():
                if is_pilot:
                    assert not pending
                    for obs,later,pr,net in atoms(proc,r,t,vote_at):
                        news[obs,k*CLOCK*FACTOR[obs[0]]][t,later] += weight*pr
                        flow += weight*pr*net
                else:
                    positive = TESTS[act][t]
                    for label,pr in [('+',positive),('-',1-positive)]:
                        if pr:
                            obs = (label if act!='W' else '')+('/'+due if due else '')
                            news[obs,k*CLOCK*RESOLUTION[due]][t,''] += weight*pr
            assert sum(sum(post.values()) for post in news.values())==total
            fields[act] = flow/total
            options[act] = flow
            policies[act] = {}
            for (obs,knext),post in news.items():
                val,policy,_,_ = tree(post,knext,h-1,b-(act!='W'),unused and not is_pilot)
                options[act] += val
                policies[act][obs] = policy
        choice = max(options,key=options.get)
        policy = {choice:policies[choice]} if choice in policies else choice
        return options[choice],policy,options,fields
    start = {(t,''):w for t,w in enumerate((1-prior,prior)) if w}
    value,plan,menu,flows = tree(start,Q(1),dates,budget,True)
    return dict(value=value,policy=plan,first=menu,flows=flows,
                best=[a for a,x in menu.items() if x==value])


def endpoints(mode):
    """Values at exact thresholds and at each adjacent one-sided limit."""
    cuts = {HALF,Q(1)}
    if mode in ('binding','public'):
        for table in TYPES:
            for g,l in table:
                for threshold in (Q(9,20),Q(3,4)):
                    x = threshold*l/(threshold*l+(1-threshold)*g)
                    for r in ([x] if mode=='binding' else [x,1-x]):
                        if HALF<r<1:
                            cuts.add(r)
    cuts = sorted(cuts)
    out = []
    for i,r in enumerate(cuts):
        for side in (-1,0,1):
            if not (0<=i+side<len(cuts)):
                continue
            z = solve(mode,r,vote_at=(r+cuts[i+side])/2)
            out.append(dict(accuracy=r,side=side,first=z['first'],value=z['value']))
    return out


def bound_check():
    """Check the continuum maxima using exact supporting endpoint values.

    On a fixed voting cell each deterministic strategy has affine value in
    r. The optimal value is convex there, so each open cell is bounded by
    its two endpoint limits. Exact ties are checked separately. A unique
    winning open endpoint yields a supremum that cannot be attained.
    """
    pub, bind = endpoints('public'), endpoints('binding')
    for rows,cut,direction,top in [
            (pub,Q(11,18),1,Q('.38606565')),
            (bind,Q(42,53),-1,Q(3094453041,16562500000))]:
        winners = [(row['accuracy'],row['side']) for row in rows
                   if row['value']==top]
        assert winners==[(cut,direction)]
        assert max(row['value'] for row in rows)==top
    # The same H-first plan attains the binding envelope on this entire
    # exceptional cell by interpolation, including the left endpoint.
    left,right = Q(3,4),Q(42,53)
    one = solve('binding',left)
    two = solve('binding',right,vote_at=left)
    assert one['policy']==two['policy'] and one['best']==two['best']==['H']
    for row in bind:
        x,side = row['accuracy'],row['side']
        if x<left or (x==left and side<0) or x>right or (x==right and side>=0):
            assert row['value']==Q('.1804')
            assert row['first']['A']<row['value'] and row['first']['P']<row['value']
    return dict(public=pub,binding=bind,binding_plan=one['policy'])


def check():
    output = {}
    for mode in MODES:
        output[mode] = {str(r):solve(mode,r) for r in GRID}
    plain = output['plain']['1']
    assert plain['value']==Q('.252376112') and plain['flows']['P']==Q('-.0245')
    for r in GRID:
        rows = {name:output[name][str(r)] for name in MODES}
        assert rows['plain']==plain
        for name in ('private','refusal','late'):
            assert rows[name]['flows']['P']==plain['flows']['P']
        for key in ('value','P'):
            def score(m):
                return rows[m]['value'] if key=='value' else rows[m]['first']['P']
            assert score('private')>=score('refusal')>=score('plain')
            assert score('late')>=score('plain')
        if r==HALF:
            for name in ('private','refusal','public','late'):
                assert rows[name]['first']==plain['first']
    bound_check()
    return output


if __name__=='__main__':
    print(json.dumps(check(),default=str,indent=2))
