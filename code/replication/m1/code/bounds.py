"""Sharp identification in the two-reform model. Fractions throughout.
Run python3 code/bounds.py example.json for a population release.
Decimal strings or rational strings are safest.
"""
from fractions import Fraction as F
from dataclasses import dataclass, fields
from itertools import combinations
import json,sys

def dec(x):
    if isinstance(x,F): return str(x)
    raise TypeError(str(type(x)))
def clip(x,l,h):return min(h,max(x,l))

@dataclass(frozen=True)
class Model:
    u:F; z:F; e:F; lo:F; hi:F; tA:F; tF:F; d1:F; d0:F; f1:F; f0:F
    G:F; L:F; H:F; K:F; cost:F
    def __post_init__(self):
        for field in fields(self):
            object.__setattr__(self,field.name,F(str(getattr(self,field.name))))
        if not (0<=self.z<=self.u<=1 and 0<=self.lo<=self.hi<=1 and
                0<=self.tA<=1 and 0<=self.tF<=1 and
                min(self.d1,self.d0,self.f1,self.f0,self.e,self.cost)>=0 and
                min(self.G,self.L,self.H,self.K)>0):
            raise ValueError('invalid primitives')
    @property
    def b(self):return 1-self.u
    @property
    def C0(self):return self.K*self.b-self.cost
    @property
    def M(self):return self.H+self.K
    def intervals(self):
        I=max(self.z-self.e,self.d1+self.d0),min(self.u,self.z+self.e)
        J=self.f1,min(self.b-self.f0,self.tF*self.b)
        B=(max(self.u*self.tA,self.d1,self.lo-J[1]),
           min(self.u-self.d0,self.hi-J[0]))
        R=(max(J[0],self.lo-(self.u-self.d0)),
           min(J[1],self.hi-max(self.tA*self.u,self.d1)))
        return dict(I=I,J=J,B=B,R=R)
    def witness(self,v):
        a,x,w,r=v
        cells=[[x,w-x,r],[a-x,self.u-a-w+x,self.b-r]]
        assert min(sum(cells,[]))>=0
        assert self.lo<=w+r<=self.hi and abs(a-self.z)<=self.e
        assert w>=self.tA*self.u and r<=self.tF*self.b
        assert min(x-self.d1,a-x-self.d0,r-self.f1,self.b-r-self.f0)>=0
        value=self.G*x-self.L*(a-x)-self.H*r+self.K*(self.b-r)-self.cost
        return dict(a=a,x=x,w=w,r=r,q=w+r,rows=cells,W=value)
    def solve(self):
        bounds=self.intervals()
        empty=[k for k,(l,h) in bounds.items() if l>h]
        if empty:return dict(status='inconsistent',empty=empty,intervals=bounds)
        i,j=bounds['I']; l,h=bounds['B']
        a=clip(self.u+self.d1-l,i,j)
        low=self.witness((a,max(self.d1,a+l-self.u),l,min(bounds['J'][1],self.hi-l)))
        a=clip(self.d0+h,i,j)
        high=self.witness((a,min(a-self.d0,h),h,max(bounds['J'][0],self.lo-h)))
        s,t=low['W'],high['W']
        assert s<=t
        status='point' if s==t else 'partial'
        signs=[sign for sign,ok in [('negative',s<0),('zero',s<=0<=t),('positive',t>0)] if ok]
        return dict(status=status,signs=signs,nonharm=s>=0,traction=[i,j],
                    intervals=bounds,low=low,high=high,W=[s,t],cutoff=self.cutoff())
    def lines(self):
        # At fixed r, the least welfare equals the maximum of c-m*r.
        i,j=self.intervals()['I']
        g=max(self.tA*self.u,self.d1)
        pieces=[((self.G+self.L)*self.d1-self.L*j,F(0)),
                (self.G*self.d1-self.L*self.u,self.L),
                (self.G*i-(self.G+self.L)*self.u,self.G+self.L)]
        return [(self.C0+c+m*y,self.M+m*h) for c,m in pieces for y,h in [(g,0),(self.lo,1)]]
    def cutoff(self):
        return max(c/m for c,m in self.lines())
    def lower(self,r):
        l,h=self.intervals()['R']
        if not l<=r<=h:raise ValueError('infeasible refusal mass')
        return max(c-m*r for c,m in self.lines())
    def segments(self):
        lo,hi=self.intervals()['R']
        pts={lo,hi}
        for (c,m),(d,n) in combinations(self.lines(),2):
            if m!=n and lo<(c-d)/(m-n)<hi:pts.add((c-d)/(m-n))
        ans=[]
        for l,h in zip(sorted(pts),sorted(pts)[1:]):
            m=(self.lower(l)-self.lower(h))/(h-l)
            if ans and ans[-1][2]==m:ans[-1]=(ans[-1][0],h,m)
            else:ans.append((l,h,m))
        return ans
    def halfspaces(self):
        # Each row represents v dot (a,x,w,r) <= rhs.
        return [((1,0,0,0),self.z+self.e),((-1,0,0,0),self.e-self.z),
                ((0,-1,0,0),-self.d1),((-1,1,0,0),-self.d0),
                ((0,1,-1,0),0),((1,-1,1,0),self.u),
                ((0,0,-1,0),-self.tA*self.u),((0,0,0,1),self.tF*self.b),
                ((0,0,0,-1),-self.f1),((0,0,0,1),self.b-self.f0),
                ((0,0,1,1),self.hi),((0,0,-1,-1),-self.lo)]

def pooled(models,weights):
    """Worst total welfare at each aggregate refusal cap breakpoint."""
    assert sum(weights)==1 and all(t>0 for t in weights)
    r=[m.intervals()['R'][0] for m in models]
    def row():
        return dict(cap=sum(t*x for t,x in zip(weights,r)),r=list(r),
                    W=sum(t*m.lower(x) for t,m,x in zip(weights,models,r)))
    ans=[row()]
    segments=[(-s,j,l,h) for j,m in enumerate(models) for l,h,s in m.segments()]
    for neg,j,l,h in sorted(segments):
        assert r[j]==l
        r[j]=h
        ans.append(row())
    return ans

if __name__=='__main__':
    with open(sys.argv[1],encoding='utf8') as fh:
        data=json.load(fh,parse_float=str)
    print(json.dumps(Model(**data).solve(),default=dec,indent=2))
