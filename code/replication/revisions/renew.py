"""Quarterly flow ledger, with a committed review every d+1 quarters."""
from fractions import Fraction as F
from dataclasses import dataclass,replace
from functools import lru_cache
Z=F(0)
I=F(1)
def add(x,y):
    return {k:x[k]+y[k] for k in x}
def scale(x,w):
    return {k:v*w for k,v in x.items()}
def total(seq):
    it=iter(seq)
    q=next(it)
    for x in it:q=add(q,x)
    return q
@dataclass(frozen=True)
class Charter:
    g:F=F(3,4)
    d:int=0
    beta:F=F(9,10)
    s:F=F(4,5)
    z:F=F(1,10)
    e:F=F(1,100)
    r:F=I
    a:F=F(1,2)
    c:F=F(1,5)
    kappa:F=F(1,10)
    def __post_init__(self):
        assert 0 < self.beta < 1 and 0 <= self.d == int(self.d)
        assert min(self.z,self.kappa,self.c)>=0 and self.z>0
        assert 0<self.e<=1
        assert all(0<=v<=1 for v in (self.g,self.s,self.a,self.r))
safe=Charter()
fixed=replace(safe,g=Z,r=Z)
fast=replace(safe,r=Z)
slow=replace(fast,g=F(1,5))
slow_safe=replace(slow,r=I)
policies={'fixed':fixed,'fast':fast,'slow':slow,'guard':safe,'slow_guard':slow_safe}

@lru_cache(None)
def current(j,b):
    assert j in ('O','R','F') and b in (0,1)
    reg=F(j=='R')
    alt=F(j=='F')
    direct=alt*(F('.15') if b==1 else F('.05'))
    harm=reg*(F('.20') if b==0 else F('.25'))
    full=reg*F('.70')-harm+direct
    pe=3*full+harm
    pn=F('.10')*reg+harm
    adoption=F('.80')*reg+direct
    approval=F('.60')*reg+direct
    prep=reg+2*alt
    eligible=20*(pe-2*adoption)
    other=20*(pn-2*adoption)
    treasury=20*(4*adoption-pe-pn)-prep
    net=2*eligible+other+treasury
    assert net==(0 if j=='O' else (1 if j==('R','F')[b] else -1))
    return dict(net=net,eligible=eligible,other=other,treasury=treasury,
                coverage=pe/3,adoption=adoption,approval=approval,full=full,prep=prep,
                fallback=F('.4')*reg,failed=F('.2')*reg,assisted=direct,
                harmful=harm,excluded=adoption-pe/3)
@lru_cache(None)
def transition(m,j,b):
    y=current(j,b)
    D=m.beta**(m.d+1)
    loss=-y['other']/20
    appeal=m.s*(1-y['full'])*int(D*m.g*loss>=m.z)
    h=m.g*appeal
    return loss,appeal,h

@lru_cache(None)
def flow(m,j,b):
    y=current(j,b)
    target=current(('R','F')[b],b)
    D=m.beta**(m.d+1)
    w=1-m.beta
    loss,p,h=transition(m,j,b)
    # Expected discount factors at entry into each subsequent state.
    x=D*h/(1-D+D*h)
    u=m.r*m.a
    v=D*u/(1-D+D*u)
    active=1-x
    restored=x*v
    suspended=x-restored
    a=add(scale(y,active),scale(target,restored))
    moves=w*(x+restored)
    petitions=w*p/(1-D+D*h)
    attempts=w*x*m.r/(1-D+D*u)
    effort=20*m.e*m.z*petitions
    bill=m.c*attempts+m.kappa*moves
    a['other']-=effort
    a['treasury']-=bill
    a['net']-=effort+bill
    a.update(moves=moves,petitions=petitions,effort=effort,attempts=attempts,
             admin=bill,restored=restored,suspended=suspended,
             incumbent=active*int(j!='O'),research=Z,investigations=Z,firstvote=y['approval'])
    assert a['net']==2*a['eligible']+a['other']+a['treasury']
    assert a['coverage']+a['excluded']==a['adoption']
    return a
if __name__=='__main__':
    for name,m in policies.items():
        for j in ('R','F'):
            for b in (0,1):
                print(name,j,b,*map(float,transition(m,j,b)),float(flow(m,j,b)['net']))

def expires(m,j,b,K):
    """One license protects K blocks. On expiry review the correct procedure."""
    assert K>=1 and isinstance(K,int)
    D=m.beta**(1+m.d)
    target=('R','F')[b]
    def back(a):
        h=transition(m,a,b)[-1]
        return D*h/(1-D+D*h)*D*m.r*m.a/(1-D+D*m.r*m.a)*D**K
    start=flow(m,j,b)
    future=flow(m,target,b)
    base=current(target,b)
    z=back(j)/(1-back(target))
    keys=('eligible','other','treasury','net','coverage','moves','attempts','adoption','effort','petitions')
    res={k:start[k]+z*(future[k]-base.get(k,Z)) for k in keys}
    assert res['net']==2*res['eligible']+res['other']+res['treasury']
    return res

