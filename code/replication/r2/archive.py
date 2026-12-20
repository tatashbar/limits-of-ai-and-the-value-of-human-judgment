"""Analytic solution for d >= 1/2 and arbitrary archive displacement.
The cubic sign identifies the retest boundary. Regret is exact for rational
displacements. The floor is enclosed by rational Bernstein subdivision.
"""
from certify import *
from pathlib import Path
import json

def cubic(l):
    return 27648*l**3-39120*l**2-545278*l+234755

def cutoff():
    a=Q('.421'); b=Q('.422')
    assert cubic(a)>0>cubic(b)
    for _ in range(55):
        m=(a+b)/2
        if cubic(m)>0:a=m
        else:b=m
    return [a,b]

def floor(l,V):
    bank=[]
    best=one
    def add(u):
        nonlocal best
        best=min(best,u[0],u[-1])
        if min(u)<best:heappush(bank,(min(u),u))
    grid=sorted(set([zero,l,1-l,one]))
    for i in [-1,1]:
        def curve(t):
            m=max(zero,min(one,t+i*l))
            return law(t,{Z[0]:1-m,Z[7]:m})
        for a,b in zip(grid,grid[1:]):
            add(along(a,b,coef(V,curve(a)),coef(V,curve(b))))
    while bank and best-bank[0][0]>Q(1,10**12):
        _,u=heappop(bank)
        a,b=split(u);add(a);add(b)
    return [min(bank[0][0],best) if bank else best,best]

def archive(l):
    l=Q(l)
    if not 0<=l<=1:raise ValueError('invalid displacement')
    S1={'D':{'d+':'R','d-':'F'}}
    S2={'D':{'d+':'R','d-':S1}}
    # The adverse endpoint archives need not be more alike than at 11/24.
    e=min(l,Q(11,24))
    pay=Q('.23')-Q('.24')*e
    U=(5-e)*(576*e+1849)/20000
    V=(e+4)*(2375-576*e)/20000
    p0=U/(U+V)
    p1=(123-24*e)/224
    assert (p1-p0)*(U+V)==cubic(e)/4480000
    p=min(p0,p1)
    g=pay-Q('.24')*p
    if l>=Q(11,24):
        assert g==0 and p==Q(1,2)
        w=zero; plan=[(one,'O')]
    else:
        w=Q('.24')/(U+V) if cubic(l)>=0 else Q(3,28)
        plan=[(1-w,S1),(w,S2 if cubic(l)>=0 else 'R')]
    mix=[(wt,t,{code(z):Q(1,4) for z in Z if z[2]==k})
         for k,(wt,t) in enumerate([(1-p,e),(p,1-e)])]
    for j in rights:
        assert verify.value(j,mix)==g
        for _,t,m in mix:
            law1=[(one,t,m)]
            assert sum(q*verify.value(j,law1,tr) for q,tr in plan)==g
            assert verify.value(j,law1)==1
    X=blank()
    for wt,tr in plan:
        v=vector(tr)
        for z in X:X[z]+=wt*v[z]
    return dict(regret=1-g,prior=p,adverse=mix,lottery=plan,floor=floor(l,X))

if __name__=='__main__':
    if len(sys.argv)>1:
        print(json.dumps(archive(Q(sys.argv[1])),indent=2,default=str))
    else:
        out={'cut':cutoff()}
        for l in ('0','1/10','1/4','2/5','.42157','.42158','.45','11/24','1/2','1'):
            r=out[l]=archive(l)
            print('archive',l,float(r['regret']),float(r['floor'][0]))
        assert out['0']['regret']==Q(333049,374900)
        dest=Path(__file__).resolve().parent/'results'
        dest.mkdir(exist_ok=True)
        (dest/'archive.json').write_text(json.dumps(out,indent=2,default=str,sort_keys=True)+'\n')

