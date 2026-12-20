"""Minimax tests for iid refusal audits. All decisions by exact integers."""
from fractions import Fraction as F
from functools import lru_cache

def terms(n,p):
    a,b=p.numerator,p.denominator-p.numerator
    assert a>0 and b>0
    term=b**n
    for k in range(n+1):
        yield term
        if k<n:
            term,rem=divmod(term*(n-k)*a,(k+1)*b)
            assert not rem

@lru_cache(None)
def optimal(n,p0,p1,alpha):
    """Reject unsafe null for k below t, randomize with gamma at t."""
    assert 0<p1<p0<1 and 0<alpha<1
    budget=alpha.numerator*p0.denominator**n
    used=success=0
    for t,(v0,v1) in enumerate(zip(terms(n,p0),terms(n,p1))):
        mass=alpha.denominator*v0
        if used+mass>=budget:
            gamma=F(budget-used,mass)
            assert 0<=gamma<=1 and used+gamma*mass==budget
            return t,gamma,(success+gamma*v1)/p1.denominator**n
        used+=mass
        success+=v1
    raise ArithmeticError

def test_sizes(cut=F(11,32),alternative=F(3,10),alpha=F(1,20),target=F(4,5)):
    results=[]
    for e in [F(0),F(1,200),F(1,100),F(7,320),F(1,40)]:
        p0,p1=cut-e,alternative+e
        rec={'error':str(e),'null_edge':str(p0),'safe_edge':str(p1),
             'alpha':str(alpha),'target':str(target)}
        if p0<=p1:
            rec['n']='impossible: overlapping audit laws'
        else:
            def attained(n):
                return optimal(n,p0,p1,alpha)[2]>=target
            lo,hi=0,1
            while not attained(hi): lo,hi=hi,2*hi
            while hi-lo>1:
                mid=(hi+lo)//2
                if attained(mid):hi=mid
                else:lo=mid
            k,g,p=optimal(hi,p0,p1,alpha)
            prev=optimal(hi-1,p0,p1,alpha)[2]
            assert prev<target<=p
            rec.update(n=hi,threshold=k,randomize_at_threshold=float(g),
                       power=float(p),previous_power=float(prev))
        results.append(rec)
    tails={}
    for n,k in [(100,30),(400,120)]:
        tails[str(n)]=float(F(sum(v for i,v in enumerate(terms(n,cut)) if i<=k),
                               cut.denominator**n))
    return dict(sizes=results,tails=tails)

if __name__=='__main__':
    import json
    print(json.dumps(test_sizes(),indent=2))
