"""Convex informed envelope, worst regret, and an interval report."""
from plans import *
def hull(m,pr,office='AH'):
    root=rows(office,m,premium=pr)
    @lru_cache(None)
    def top(t):
        return opt(root,(t,1-t))
    def visit(l,h):
        x,u,a=top(l); y,v,b=top(h)
        if expected(u,h)==y:return [[l,h,u,a]]
        if expected(v,l)==x:return [[l,h,v,b]]
        t=(v[1]-u[1])/(u[0]-u[1]-v[0]+v[1])
        assert l<t<h
        if expected(u,t)==top(t)[0]:return [[l,t,u,a],[t,h,v,b]]
        return visit(l,t)+visit(t,h)
    res=[]
    for l,h,u,a in visit(Z,I):
        assert top(l)[0]==expected(u,l) and top(h)[0]==expected(u,h)
        if res and res[-1][2]==u:res[-1][1]=h
        else: res.append([l,h,u,a])
    return res

def value(h,t):
    return max(expected(v,t) for l,r,v,p in h)
def gap(h,l,r):
    if l==r:return Z,l
    a,b=value(h,l),value(h,r)
    return max((a+(b-a)*(t-l)/(r-l)-value(h,t),t)
                for t in [l,r]+[e[0] for e in h if l<e[0]<r])
def partition(h,eps=Z,n=44):
    def pair(t):
        return gap(h,Z,min(I,t+eps))[0],gap(h,max(Z,t-eps),I)[0]
    l=Z;r=I
    for i in range(n):
        t=(l+r)/2
        x,y=pair(t)
        if x<=y:l=t
        else:r=t
    return l,r,max(pair(l)[0],pair(r)[1]),min(max(pair(l)),max(pair(r)))


def cutoff(m):
    a=solve(m)['common']['A']
    t=a['prior']
    assert len(a['plans'])==2 and (a['plans'][0][2][0]-a['plans'][0][2][1])*(a['plans'][1][2][0]-a['plans'][1][2][1])<0
    f=Z
    steps=[]
    for k in range(100):
        z=bayes('AH',m,t,premium=f)
        excess=z['value']-a['floor']
        steps.append((f,excess,z['average']['investigations'],z['tree']))
        if not excess:break
        assert excess>0 and z['average']['investigations']>0
        f+=excess/z['average']['investigations']
    assert not excess
    last=steps[-2][-1]
    assert mixledger(account('AH',last,m,premium=f),t)['net']==a['floor']
    return dict(prior=t,value=a['floor'],price=f,steps=steps,file_plans=a['plans'])

