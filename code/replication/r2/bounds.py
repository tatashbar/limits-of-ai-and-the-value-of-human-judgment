"""Two-sided certificate on arbitrary rational local and archive transport radii.
Usage: python3 -B replication/r2/bounds.py --local 1/8 --archive 1/16 --pieces 2
The number of constraints and the cost of exact rational simplex grow with pieces.
"""
from choice import *
from drift import unique_solution
from itertools import combinations
import argparse,json

@lru_cache(None)
def section(d,m):
    """Vertices at terminal margin m, including all active local restrictions."""
    found=set()
    for k in range(2,5):
        for cols in combinations(Z,k):
            for rows in combinations((0,1),k-2):
                A=[[1]*k,[z[2] for z in cols]]+[[z[j]-z[2] for z in cols] for j in rows]
                for rhs in product((-d,d),repeat=k-2):
                    v=unique_solution(A,(1,m)+rhs)
                    if v is None or min(v)<0: continue
                    if any(abs(sum(x*(z[j]-z[2]) for x,z in zip(v,cols)))>d for j in (0,1)):continue
                    found.add(population(dict(zip(cols,v)))[1])
    return found

def samples(d,r,n,lo=zero,hi=one):
    # Lift each vertex of the p-polytope and cut with both sloping faces
    # |m-t|<=r. A face at fixed t requires any new p vertex to have m=t+-r.
    if not (0<=d<=1 and 0<=r<=1 and 0<=lo<=hi<=1 and n>=1):
        raise ValueError("Radii and band must be in [0,1] and pieces positive.")
    v=base(d)
    found=set()
    for m,p in v:
        a,b=max(lo,m-r),min(hi,m+r)
        if a<=b: found.update([(a,p),(b,p)])
    for i in range(n+1):
        t=lo+(hi-lo)*Q(i,n)
        found.update((t,p) for m,p in v if abs(m-t)<=r)
        for m in set((t-r,t+r)):
            if 0<=m<=1:found.update((t,p) for p in section(d,m))
    if not found:raise ValueError("Empty completion class")
    return sorted(found)

def bounds(d,r,n,allowed,fee,own,lo=zero,hi=one):
    ps=samples(d,r,n,lo,hi)
    result=solve(ps,allowed,fee,own)
    val=result['regret']
    gap=Q(3,8)*(hi-lo)/n
    # Correlation with t is unchanged inside the mixture over genuine laws.
    return dict(local=d,archive=r,interval=[lo,hi],pieces=n,count=len(ps),office=allowed,
                fee=fee,within=own,regret=[val,val+gap],
                policy_welfare_floor=[result['floor']-gap,result['floor']],
                plans=result['plans'],adversary=[(w,t,{code(z):v for z,v in p}) for w,(t,p) in result['adverse']])

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for attr,val in [('local','0'),('archive','0'),('fee','0'),('low','0'),('high','1')]:
        parser.add_argument('--'+attr,type=Q,default=Q(val))
    parser.add_argument('--pieces',type=int,default=1)
    parser.add_argument('--within',action='store_true')
    parser.add_argument('--office',choices=['A','H','AH','mix','standalones'],default='AH')
    a=parser.parse_args()
    offices={'mix':tuple(rights),'standalones':('A','H')}.get(a.office,(a.office,))
    if a.within and len(offices)!=1:parser.error('Within-office loss requires one fixed office.')
    if not 0<=a.fee<=1:parser.error('Select a setup fee in [0,1].')
    print(json.dumps(bounds(a.local,a.archive,a.pieces,offices,a.fee,a.within,a.low,a.high),
                     indent=2,sort_keys=True,default=str))

