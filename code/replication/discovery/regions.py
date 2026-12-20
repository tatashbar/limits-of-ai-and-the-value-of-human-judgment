"""Exact affine envelopes and robust games over common histories."""
from discovery import *

def columns(j,laws):
    """Assemble plan returns across (model, prior) pairs before maximization."""
    def merge(states):
        x=states[0]
        assert all(s[0].keys()==x[0].keys() and s[1].keys()==x[1].keys() for s in states)
        end={a:tuple(dot(p,s[0][a]) for s,(_,p) in zip(states,laws)) for a in x[0]}
        tests={}
        for a,children in x[1].items():
            tests[a]={}
            for o in children:
                edges=[s[1][a][o] for s in states]
                fees=tuple(dot(p,y[0]) for y,(_,p) in zip(edges,laws))
                tests[a][o]=(fees,merge([y[1] for y in edges]))
        return end,tests
    return merge([build(m,j) for m,_ in laws])

def opt(node,w,tree=None):
    end,tests=node
    if isinstance(tree,str):return dot(w,end[tree]),end[tree],tree
    top=None
    if tree is None:
        for a,v in end.items():
            value=dot(w,v)
            if top is None or value>top[0]:top=value,v,a
    for a in (tests if tree is None else tree):
        v=(zero,)*len(w)
        plan={}
        for o,(cost,kid) in tests[a].items():
            _,g,tr=opt(kid,w,None if tree is None else tree[a][o])
            v=plus(v,plus(cost,g))
            plan[o]=tr
        value=dot(w,v)
        if top is None or value>top[0]:top=value,v,{a:plan}
    return top

def line(v,x):return v[0]+(v[1]-v[0])*x

def hull(j,laws):
    """Call the best-response oracle at candidate intersections until certified."""
    root=columns(j,laws)
    @lru_cache(None)
    def response(x):
        return opt(root,(1-x,x))
    def between(l,r,v,u):
        if v[1]==u[1] or line(v[1],r)==u[0]:return [(l,r,v[1],v[2])]
        if line(u[1],l)==v[0]:return [(l,r,u[1],u[2])]
        a,b=v[1]; c,d=u[1]
        x=(a-c)/(a-c+d-b)
        assert l<x<r
        mid=response(x)
        if mid[0]==line(v[1],x):
            return [(l,x,v[1],v[2]),(x,r,u[1],u[2])]
        assert mid[0]>line(v[1],x)
        return between(l,x,v,mid)+between(x,r,mid,u)
    parts=between(F(0),F(1),response(F(0)),response(F(1)))
    out=[]
    for a,b,v,t in parts:
        assert response(a)[0]==line(v,a) and response(b)[0]==line(v,b)
        if out and out[-1][2]==v:out[-1][1]=b
        else:out.append([a,b,v,t])
    return out

def active(h,x):
    return next((v,t) for a,b,v,t in h if a<=x<=b)

def comparison(laws):
    curves={j:hull(j,laws) for j in offices}
    grid=sorted(set(x for c in curves.values() for a,b,v,t in c for x in (a,b)))
    cuts=set(grid)
    for a,b in zip(grid,grid[1:]):
        v,u=[active(curves[j],(a+b)/2)[0] for j in ('A','H')]
        l,r=line(v,a)-line(u,a),line(v,b)-line(u,b)
        if l*r<0:cuts.add(a+(b-a)*l/(l-r))
    nodes=[]
    for x in sorted(cuts):
        z=[line(active(curves[j],x)[0],x) for j in offices]
        diff=z[2]-max(z[:2])
        assert diff>=0
        nodes.append((x,*z,diff))
    return dict(curves=curves,nodes=nodes)


def population(lo=zero,hi=F(1),cap=F(1)):
    lo,hi,cap=map(F,(lo,hi,cap))
    assert 0<=lo<=hi<=1 and 0<=cap<=1
    return sorted(set((p,1-p-z,z) for p in (lo,hi,1-cap) if lo<=p<=hi
                      for z in (zero,min(1-p,cap))))

def robust_game(models,observed,keep=False):
    laws=[(m,p) for m in models for p in observed]
    roots={j:columns(j,laws) for j in offices}
    n=len(laws)
    oracle={j:[opt(roots[j],[int(k==i) for k in range(n)])[0] for i in range(n)]
            for j in offices}
    common=[max(col) for col in zip(*oracle.values())]
    def solvegame(allowed,own):
        target=oracle[allowed[0]] if own else common
        policies=[(allowed[0],(zero,)*n,'O')]
        A=[[4-x for x in target]]
        while True:
            mix,mu,value=game(A)
            replies={j:opt(roots[j],mu) for j in allowed}
            j=max(allowed,key=lambda j:replies[j][0])
            best,v,t=replies[j]
            assert 4-dot(mu,target)+best>=value
            if 4-dot(mu,target)+best==value:break
            row=[4-r+x for r,x in zip(target,v)]
            assert row not in A
            A.append(row)
            policies.append((j,v,t))
        prize=[dot(mix,arr) for arr in zip(*(p[1] for p in policies))]
        loss=max(t-x for t,x in zip(target,prize))
        assert loss==4-value==dot(mu,target)-best
        return dict(regret=loss,floor=min(prize),pay=prize,adverse=mu,
                    plans=[(w,*p) for w,p in zip(mix,policies) if w])
    return dict(points=[(m.stale,p) for m,p in laws],oracle=oracle,
        common={j:solvegame([j],False) for j in offices},
        within={j:solvegame([j],True) for j in offices},
        standalone=solvegame(('A','H'),False),lottery=solvegame(offices,False))

def settings(m=base):
    return dict(new=[(m,prior(0)),(m,prior(1))],
        stale=[(replace(m,stale=F(g)),uniform) for g in (0,1)],
        reach=[(replace(m,reach=F(g)),uniform) for g in (0,1)])

def summary(label,q):
    print(label)
    for j,c in q['curves'].items():
        print(j,len(c),[(round(float(a),7),first(t)) for a,b,v,t in c])
    print('nodes',len(q['nodes']))
    print('gain',[(round(float(x),6),round(float(d),7)) for x,a,b,c,d in q['nodes']])
if __name__=='__main__':
    for key,laws in settings().items():
        summary(key,comparison(laws))
    res=robust_game([base],population())
    for k,r in res['common'].items():print(k,r['regret'],float(r['regret']),r['adverse'],[(float(w),first(t)) for w,j,v,t in r['plans']])

