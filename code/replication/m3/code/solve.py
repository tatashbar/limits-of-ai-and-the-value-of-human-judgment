"""Exact two-state support-vector recursion, interval and primal-dual certificates."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from economy import Params, add, scale, mul, mean, stops as terminal
from institutions import start as initial, menus as experiments
def stops(c,s):return terminal(c.config,s)

@dataclass(frozen=True)
class Plan:
    v:tuple
    a:str
    children:tuple=()
    @property
    def m(self):return self.v[1]-self.v[0]
    def tree(self):
        if not self.children:return self.a
        return {self.a:{key:node.tree() for key,node in self.children}}
    def data(self):
        return {'payoffs':self.v,'tree':self.tree()}

def crossing(u,w):return (u.v[0]-w.v[0])/(w.m-u.m)

def hull(items):
    # Upper envelope of lines, retaining open pieces on [0,1].
    # Tied points are covered by the two neighboring lines.
    out=[]
    for node in sorted(items,key=lambda n:(n.m,-n.v[0])):
        if out and out[-1].m==node.m:continue
        while len(out)>1 and crossing(out[-2],out[-1])>=crossing(out[-1],node):out.pop()
        out.append(node)
    while len(out)>1 and crossing(out[0],out[1])<=0:out.pop(0)
    while len(out)>1 and crossing(out[-2],out[-1])>=1:out.pop()
    return tuple(out)

def edges(lines):
    return [Q(0)]+[crossing(l,r) for l,r in zip(lines,lines[1:])]+[Q(1)]
def winner(lines,p):return max(lines,key=lambda n:mean(n.v,p))

@lru_cache(None)
def by_action(c,s):
    res={a:(Plan(v,a),) for a,v in stops(c,s).items()}
    for a,(gain,news) in experiments(c,s).items():
        bundle=(Plan(gain,a),)
        for name,prob,sn in news:
            children=frontier(c,sn)
            bundle=hull(Plan(add(l.v,mul(prob,r.v)),a,l.children+((name,r),))
                       for l in bundle for r in children)
        res[a]=bundle
    return res

@lru_cache(None)
def frontier(c,s):
    return hull(n for group in by_action(c,s).values() for n in group)

def replay(c,s,n):
    if not n.children:
        out=stops(c,s)[n.a]
    else:
        out,news=experiments(c,s)[n.a]
        assert [k for k,_ in n.children]==[t[0] for t in news]
        for (_,child),(_,prob,sn) in zip(n.children,news):
            out=add(out,mul(prob,replay(c,sn,child)))
    assert out==n.v
    return out

def dual(lines):
    informed=(lines[0].v[0],lines[-1].v[1])
    def lb(p):return mean(informed,p)-mean(winner(lines,p).v,p)
    p=max(edges(lines),key=lb)
    optimal=[n for n in lines if mean(n.v,p)==mean(winner(lines,p).v,p)]
    L,R=optimal[0],optimal[-1]
    t=informed[1]-informed[0]
    if L.m==R.m:w=Q(1)
    else:w=(R.m-t)/(R.m-L.m)
    assert 0<=w<=1
    v=add(scale(L.v,w),scale(R.v,1-w))
    gaps=tuple(b-a for b,a in zip(informed,v))
    assert gaps[0]==gaps[1]==lb(p)>=0
    return dict(informed=informed,least_favorable=p,regret=lb(p),
                left=L.data(),right=R.data(),weight_left=w,achieved=v,gaps=gaps)

def summarize(c):
    s=initial(c)
    lines=frontier(c,s)
    bp=edges(lines)
    p=Q(1,2)
    for n in lines:replay(c,s,n)
    optimal=winner(lines,p)
    ans=dict(bayes=optimal.data(),bayes_value=mean(optimal.v,p),
             minimax=dual(lines),pieces=[dict(interval=[x,y],**l.data())
                 for x,y,l in zip(bp,bp[1:],lines)],
             first_actions={a:mean(winner(group,p).v,p)
                            for a,group in by_action(c,s).items()})
    return ans

if __name__=='__main__':
    import json
    print(json.dumps(summarize(__import__("institutions").Office()),default=str,indent=2))
