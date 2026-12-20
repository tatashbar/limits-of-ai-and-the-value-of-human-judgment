"""Uniform local strip, exact sign measurement, archive transport and controls."""
import json
from pathlib import Path
from generate import check_dual, check_primal,clean
from certify import *
from bounds import samples,bounds
from incidence import ledger

def strip():
    out=[]
    for i in range(21):
        d=Q(i,400)
        ps=base(d);ep=endpoints(ps)
        if i:
            joint=solve(ep,('AH',))
            assert all("'D'" not in repr(tree) for w,j,tree in joint['plans'])
            plan=check_primal(ps,joint)
            gap=min(s['regret'] for s in lower)-plan['regret']
            assert gap>Q('.0004')
            out.append(dict(low=d-Q(1,400),high=d,margin=gap,primal=plan,dual=lower))
        if i<20:
            lower=[dict(office=j,**check_dual(ep,solve(ep,(j,)))) for j in ('A','H')]
    return out

def transport():
    # At T=0 and T=1 take independent fair local regime bits. Same L and P experiment laws.
    # Check the two archive rows against unrestricted optimal continuations.
    out={}
    for lam in map(Q,['0','1/10','1/4','2/5','11/24','1/2']):
        ps=[law(t,{z:Q(1,4) for z in Z if z[2]==k}) for t,k in [(lam,0),(1-lam,1)]]
        dual=verify.first_actions('AH',[(Q(1,2),p[0],source(p)) for p in ps])
        Delta=(1-2*lam)/8
        single=Q('.96')*Delta-Q('.01')
        assert dual['D']==single+max(zero,Q('.192')*Delta-Q('.01125'))/2
        assert max(dual.values())==max(0,dual['D'])
        rho=Q(3,28)
        T={'D':{'d+':'R','d-':'F'}}
        gains=[]
        for P in ps:
            m=[(one,P[0],source(P))]
            gains.append((1-rho)*verify.value('AH',m,T)+rho*verify.value('AH',m,'R'))
        assert gains[0]==gains[1]==Q(25,28)*single
        out[str(lam)]=dict(equal_prior_first=dual,centered_endpoints=gains)
    return out

def control():
    two=[population({Z[0]:one}),population({Z[7]:one})]
    mix=[(Q(1,2),P[0],source(P)) for P in two]
    vals={j:verify.value(j,mix) for j in rights}
    assert list(vals.values())==list(map(Q,['.252376112','.25217922128','.25340451872']))
    controls={}
    for j in rights:
        stopping={a:verify.value(j,mix,a) for a in ('R','F','O')}
        assert not any(stopping.values())
        actions=verify.first_actions(j,mix)
        controls[j]=dict(prior_value=vals[j],first=actions)
    for x in (0,1):
        m=[(one,t,p) for _,t,p in mix[x:x+1]]
        assert verify.value('AH',m)==1
    # The full-information sign outcomes and target ledger at the endpoints.
    controls['sign_ledger']=[ledger('F',two[0]),ledger('R',two[1])]
    # One slab test with an exact margin, and an off-table example.
    assert len(samples(zero,zero,1,Q('.5'),Q('.5')))==6
    s=bounds(zero,zero,1,('AH',),zero,False,Q('.5'),Q('.5'))
    assert s['regret']==[Q('.25340451872')]*2
    controls['exact_half']=s
    return controls

if __name__=='__main__':
    out=dict(controls=control(),transport=transport(),strip=strip())
    print('PASS 20 closed d intervals, minimum fee margin',float(min(r['margin'] for r in out['strip'])))
    path=Path(__file__).resolve().parent/'results'
    path.mkdir(exist_ok=True)
    (path/'sensitivity.json').write_text(json.dumps(out,indent=2,sort_keys=True,default=str)+'\n')

