"""Discovery with a finite budget, latent file failure and endogenous contact.
Research charges and budget in hundredths of a dynamic unit.
A pure policy is a filing string or {action: {observation: subtree}}.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from dataclasses import dataclass,replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from drift import game
if not __debug__:raise RuntimeError("Keep assertions enabled")
D=F(24,25)
third=F(1,3)
uniform=(third,)*3
zero=F(0)
offices=('A','H','AH')
files=('R','F','R2')
def prior(x):
    x=F(x)
    return ((1-x)/2,)*2+(x,)
def dot(a,b):return sum(u*v for u,v in zip(a,b))

@dataclass(frozen=True)
class Model:
    budget:int=10
    T:int=3
    stale:F=F(1,4)
    match:F=F(7,10)
    feeS:int=2
    outsourceS:int=8
    outsourceL:int=9
    hand:int=1
    lag:int=1
    conflict:int=1
    feeG:int=1
    high:F=F(3,4)
    low:F=F(1,4)
    reach:F=F(1)
    forced:bool=False
    waive_null:bool=False
    def __post_init__(self):
        assert min(self.T,self.budget,self.feeS,self.outsourceS,self.outsourceL,
                   self.lag,self.conflict,self.hand,self.feeG)>=0
        assert all(0<=x<=1 for x in (self.stale,self.match,self.low,self.high,self.reach))
base=Model()

@lru_cache(None)
def field(a,b,low,high,access):
    """Contact, participation, strategic statement, then independent verification."""
    q=low if a[-1]=='-' else high
    i=None if a[0]=='U' else int(a[1])
    reach=access*((F('.8'),F('.7'),F('.5'))[b] if i is None else
                  F('.96') if i==b else F('.25'))
    out=defaultdict(F)
    out['miss']=1-reach
    for mass,gain in ((F(3,4),zero),(F(1,4),F(1,5))):
        rent=gain-F(3,5)*q
        reply=F(4,5)+max(zero,rent)
        out['refuse']+=reach*mass*(1-reply)
        for mark,v in (('v',q),('p',1-q)):
            lie=rent>0 and mark=='p'
            label=(str((b+int(lie))%3) if i is None else
                   ('Y' if ((i==b)!=lie) else 'N'))
            out[mark+label]+=reach*mass*reply*v
    assert sum(out.values())==1
    return {k:v for k,v in out.items() if v}

@lru_cache(None)
def search(m,b,previous):
    fresh=lambda j:m.match*(j==str(b))+(1-m.match)/3
    w=m.stale*int(all(i=='0' for i in previous))
    v=1-m.stale
    for x in previous:v*=fresh(x)
    if not w+v:return {'0':F(1)}
    return {j:(w*(j=='0')+v*fresh(j))/(w+v) for j in '012'}

def mismatch(route,label,screen):
    if label in ('miss','refuse'):return False
    if route.startswith('U'):return label[1]!=screen
    return (label[1]=='Y')!=(route[1]==screen)
def plus(x,y):return tuple(a+b for a,b in zip(x,y))
def multiply(x,y):return tuple(a*b for a,b in zip(x,y))

def service(m,office,a):
    if a=='G':return m.feeG
    if a=='S':return m.feeS+(m.outsourceS if office=='H' else 0)
    return 3+(a[0]=='U')+2*(a[-1]=='+')+(m.outsourceL if office=='A' else 0)

def terminal(action,t):
    return tuple(D**t*((1 if files[b]==action else -1) if action!='O' else 0)
                 for b in range(3))

@lru_cache(maxsize=32)
def build(m,office):
    """Information sets with ex ante masses conditional on each barrier."""
    assert office in offices
    def expand(t,wallet,unlocked,pages,local,last,weight):
        both=bool(pages and local)
        valid=not m.forced or both
        terminal_actions=['O','R','F']+(['R2'] if unlocked else [])
        ends={a:multiply(weight,terminal(a,t)) for a in terminal_actions} if valid else {}
        more={}
        if t<m.T:
            menu=(['S'] if len(pages)<2 else [])+([] if unlocked else ['G'])
            if not local:
                menu+=[k+sig for k in ['U','Q0','Q1']+(['Q2'] if unlocked else [])
                       for sig in ['-','+']]
            for a in menu:
                kind=a if a in ('S','G') else 'L'
                switch=int(bool(last and kind!='G' and kind!=last))
                when=t+1+switch*m.lag
                fixed=service(m,office,a)+switch*m.hand
                hold=switch*m.conflict
                if m.waive_null and kind=="S" and local and local[1] in ("miss","refuse"):hold=0
                if when>m.T or fixed+hold>wallet: continue
                laws=[search(m,b,pages) if kind=='S' else {'add':F(1)} if kind=='G'
                      else field(a,b,m.low,m.high,m.reach) for b in range(3)]
                kids={}
                for o in (list("012") if kind=="S" else ["add"] if a=="G" else ["miss","refuse"]+[v+r for v in "pv" for r in ("012" if a[0]=="U" else "NY")]):
                    joint=multiply(weight,tuple(row.get(o,zero) for row in laws))
                    # Keep zero-mass records for common off-path comparisons.
                    fp=pages+(o,) if kind=='S' else pages
                    fl=(a,o) if kind=='L' else local
                    conflict=int(switch and mismatch(*fl,fp[-1]))
                    cost=fixed+m.conflict*conflict
                    fee=tuple(-x*cost/100 for x in joint)
                    unlock=unlocked or a=='G' or (a=='S' and o=='2') or (a[0]=='U' and o in ('p2','v2'))
                    child=expand(when,wallet-cost,unlock,fp,fl,kind if kind!='G' else last,joint)
                    if child is None: break
                    kids[o]=(fee,child,switch,conflict)
                else: more[a]=kids
        if not (ends or more):return None
        return (ends,more,weight,t,wallet,unlocked,pages,local)
    return expand(0,m.budget,False,(),None,None,(F(1),)*3)

def options(node,pi):
    ends,more=node[:2]
    for a,v in ends.items():yield dot(pi,v),v,a
    for a,children in more.items():
        val=(zero,)*3
        tree={}
        for o,(fee,child,_,_) in children.items():
            _,v,tr=best_node(child,pi)
            val=plus(val,plus(fee,v))
            tree[o]=tr
        yield dot(pi,val),val,{a:tree}

def best_node(node,pi):
    return max(options(node,pi),key=lambda x:x[0])

def solve(m,office,pi=uniform):
    assert min(pi)>=0 and sum(pi)==1
    node=build(m,office)
    if node is None:raise ValueError('Infeasible charter')
    val,v,tr=best_node(node,pi)
    return dict(value=val,vector=v,tree=tr,office=office)

def first(tree):
    return tree if isinstance(tree,str) else next(iter(tree))

def menu(m,office,pi=uniform):
    return {first(t):v for v,_,t in options(build(m,office),pi)}

def regimes(m,office,pi=uniform):
    x=solve(m,office,pi)
    return (office,first(x['tree']),float(x['value']),list(map(float,x['vector'])))

if __name__=='__main__':
    for j in offices:
        print(regimes(base,j))
        print(solve(base,j)['tree'])
        print({k:float(v) for k,v in menu(base,j).items()})

