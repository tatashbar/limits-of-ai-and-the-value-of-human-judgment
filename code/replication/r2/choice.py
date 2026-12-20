"""Common and own-office minimax games. Exact rational arithmetic.
Tape: diagnostic regime, pilot regime, filing regime, then prospective archive
readings (one per possible date). No adviser observes the tape.
"""
import sys
from pathlib import Path
from itertools import product
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from check_coupled8 import Z, experiment, rights
from drift import game, laws as marginal_vertices
if not __debug__:
    raise SystemExit('Do not disable assertions')
zero,one=Q(0),Q(1)
S=list(product((0,1),repeat=5))
stop={'R':1,'F':-1,'O':0}
def code(z):
    return ''.join(map(str,z))

def law(t,p):
    return (Q(t),tuple(sorted((z,Q(v)) for z,v in p.items() if v)))

def population(p):
    return law(sum(v*z[2] for z,v in p.items()),p)

def base(d):
    return [population(p) for p in marginal_vertices(Q(d))]

def interpolate(p,q,x):
    return law((1-x)*p[0]+x*q[0],{z:(1-x)*dict(p[1]).get(z,0)+x*dict(q[1]).get(z,0) for z in Z})

def tape(P):
    t,p=P
    a=Q(3,8)+t/8
    out={z+(i,j):v*(a if i else 1-a)*(a if j else 1-a)
         for z,v in p for i,j in product((0,1),repeat=2)}
    assert sum(out.values())==1
    return out

def pool(weights,ps):
    m=defaultdict(Q)
    for y,P in zip(weights,ps):
        if y:
            for b,v in tape(P).items(): m[b]+=v*y
    return dict(m)

def dot(x,y):
    return sum(w*y[z] for z,w in x.items())

def blank():
    return dict.fromkeys(S,zero)

@lru_cache(None)
def events(a,z,t):
    if a=='D':
        return -Q('.01'),[('d+' if z[3+t] else 'd-','',one,one,one)]
    return experiment(a,z[0] if a=='L' else z[1])

@lru_cache(None)
def expand():
    root={}
    for a in ('D','L','plain','public'):
        r,first=blank(),{}
        for z in S:
            T=2*z[2]-1
            r[z],atoms=events(a,z,0)
            for lab,due,p,h,g in atoms:
                if lab not in first: first[lab]=blank(),{}
                stop1,second=first[lab]
                stop1[z]+=T*p*Q('.96')*h
                actions=['D','L']
                if due: actions+=['W']
                if a in ('L','D'): actions+=['plain','public']
                for b in actions:
                    if b not in second: second[b]=blank(),defaultdict(blank)
                    v,leaves=second[b]
                    flow,after=events(b,z,1)
                    v[z]+=p*flow
                    for obs,_,q,m,_ in after:
                        label=obs+(':'+due if due else '')
                        leaves[label][z]+=T*p*q*Q('.9216')*g*m
        root[a]=r,first
    return root

def optimize(j,u,by_action=False):
    def terminal(v):
        d=dot(u,v)
        return abs(d),('R' if d>=0 else 'F')
    actions={a:(sum(w*(2*z[2]-1)*k for z,w in u.items()),a) for a,k in stop.items()}
    for a,(flow,first) in expand().items():
        if a in ('plain','public') and a not in rights[j]: continue
        total=dot(u,flow)
        cont={}
        for lab,(now,second) in first.items():
            val,choice=terminal(now)
            for b,(cost,leaves) in second.items():
                if b in ('plain','public') and b not in rights[j]: continue
                new=dot(u,cost)
                rules={}
                for k,v in leaves.items():
                    g,r=terminal(v)
                    new+=g
                    rules[k]=r
                if new>val: val,choice=new,{b:rules}
            total+=val
            cont[lab]=choice
        actions[a]=total,{a:cont}
    if by_action: return {a:g for a,(g,tr) in actions.items()}
    return max(actions.values(),key=lambda v:v[0])

def vector(tree):
    if isinstance(tree,str): return {z:(2*z[2]-1)*stop[tree] for z in S}
    (a,choices),=tree.items()
    flow,first=expand()[a]
    J=flow.copy()
    for obs,(now,second) in first.items():
        node=choices[obs]
        if isinstance(node,str):
            for z in S:J[z]+=now[z]*stop[node]
        else:
            (b,rule),=node.items()
            r,leaves=second[b]
            for z in S:
                J[z]+=r[z]+sum(stop[rule[l]]*v[z] for l,v in leaves.items())
    return J


@lru_cache(None)
def oracle(j,P):
    return optimize(j,tape(P))[0]

def merged(plans,weights,costs):
    return {z:sum(w*(v[z]-costs[o]) for w,(o,tree,v) in zip(weights,plans) if w) for z in S}

def solve(ps,allowed=('A','H','AH'),fee=zero,own=False):
    costs=dict(A=zero,H=zero,AH=fee)
    assert 0<=fee<=1 and (not own or len(allowed)==1)
    rewards=[max(oracle(o,P)-costs[o] for o in (allowed if own else rights)) for P in ps]
    plans=[(o,'O',vector('O')) for o in allowed]
    def row(o,v):
        return [4-b+dot(tape(P),v)-costs[o] for P,b in zip(ps,rewards)]
    A=[row(o,vec) for o,tr,vec in plans]
    while True:
        x,y,h=game(A)
        u=pool(y,ps)
        vals={o:optimize(o,u) for o in allowed}
        j=max(allowed,key=lambda o:vals[o][0]-costs[o])
        g,tree=vals[j]
        vec=vector(tree)
        assert dot(u,vec)==g
        v=4-sum(w*b for w,b in zip(y,rewards))+g-costs[j]
        assert v>=h
        if v==h:break
        r=row(j,vec)
        assert r not in A
        A.append(r)
        plans.append((j,tree,vec))
    R=4-h
    V=merged(plans,x,costs)
    assert max(b-dot(tape(P),V) for P,b in zip(ps,rewards))==R
    return dict(regret=R, office=list(allowed),fee=fee,own=own,
                plans=[(w,o,tree) for w,(o,tree,vec) in zip(x,plans) if w],
                adverse=[(w,P) for w,P in zip(y,ps) if w],vector=V,
                floor=min(dot(tape(P),V) for P in ps))

def brief(result):
    print(' '.join(result['office']),float(result['regret']),float(result['floor']),
          [(round(float(w),5),o,next(iter(tree))) for w,o,tree in result['plans']],
          [(round(float(w),4),round(float(P[0]),4)) for w,P in result['adverse']],flush=True)

if __name__=='__main__':
    for d in sys.argv[1:] or ['0','1/10','1']:
        ps=base(d)
        print(d,len(ps),flush=True)
        for o in [('A',),('H',),('AH',),('A','H')]:
            brief(solve(ps,o))

