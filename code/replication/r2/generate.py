"""Build and cross-check the certificates of Section 8 and Appendix D."""
from certify import *
from incidence import rule_ledger
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
def clean(P):
    return {'t':P[0],'p':source(P)}

def mix_adverse(s):
    return [(w,P[0],source(P)) for w,P in s['adverse']]

def check_dual(ps,s):
    fee=s['fee']
    assert sum(w for w,_ in s['adverse'])==1
    assert all(w>0 and P in ps and P[0] in (0,1) for w,P in s['adverse'])
    assert abs(1-2*s['adverse'][0][1][0])==1
    mix=mix_adverse(s)
    b={j:verify.value(j,mix)-(fee if j=='AH' else 0) for j in s['office']}
    assert 1-max(b.values())==s['regret']
    return {'fee':fee,'regret':s['regret'],'best_net':b,
            'adverse':[dict(weight=w,**clean(P)) for w,P in s['adverse']]}

def check_primal(ps,s):
    assert sum(w for w,j,tree in s['plans'])==1 and all(w>0 for w,j,tree in s['plans'])
    # At three t values for each pure latent triple, check the entire quadratic
    # conditional polynomial with a second implementation from exported kernels.
    for z in Z:
        for t in [zero,Q(1,2),one]:
            q=law(t,{z:one})
            price=sum(w*s['fee'] for w,j,tree in s['plans'] if j=='AH')
            v=sum(w*verify.value(j,[(one,t,source(q))],tree) for w,j,tree in s['plans'])-price
            assert v==dot(tape(q),s['vector'])
    lo,hi=cert_bound(ps,s)
    assert lo<=hi<=lo+Q(1,10**12)
    return dict(floor=[lo,hi],fee=s['fee'],regret=s['regret'],plans=s['plans'])

def fee_table(d):
    ps=base(d)
    assert set(ps)=={law(t,{tuple(map(int,z)):v for z,v in p.items()}) for t,p in verify.vertices(d)}
    ep=endpoints(ps)
    results={'vertices':len(ps),'fixed':{}}
    for j in rights:
        s=solve(ep,(j,))
        fixed=check_primal(ps,s)
        fixed.update(check_dual(ep,s))
        cases=[population({Z[0]:one}),population({Z[-1]:one}),
               population({Z[1]:Q('.5'),Z[6]:Q('.5')})]
        fixed['incidence']=[dict(**clean(P),**rule_ledger(s,P)) for P in cases]
        results['fixed'][j]=fixed
        print('fixed',d,j,float(s['regret']),float(fixed['floor'][0]),flush=True)
    v=results['fixed']
    results['fixed_price']=min(v['A']['regret'],v['H']['regret'])-v['AH']['regret']
    assert results['fixed_price']>=0
    assert v['H']['regret']==solve(ep,('A','H'))['regret']
    # Derive candidate lines and verify their breakpoints against full best responses.
    active=[]
    for f in ([zero,Q('.002'),one] if d<Q(1,4) else [one]):
        s=solve(ep,fee=f)
        row=check_primal(ps,s)
        w=sum((w for w,j,t in s['plans'] if j=='AH'),zero)
        row.update(slope=w,intercept=s['regret']-f*w,base_floor=[x+f*w for x in row['floor']])
        active.append(row)
    nodes=[zero]
    for l,r in zip(active,active[1:]):
        x=(r['intercept']-l['intercept'])/(l['slope']-r['slope'])
        assert nodes[-1]<x<one
        nodes.append(x)
    nodes.append(one)
    results['lottery']=active
    results['dual']=[]
    for k,x in enumerate(nodes):
        exact=solve(ep,fee=x)
        results['dual'].append(check_dual(ep,exact))
        for row in active[max(k-1,0):k+1]:
            assert row['intercept']+x*row['slope']==exact['regret']
    assert active[0]['intercept']==v['AH']['regret']
    assert active[-1]['slope']==0 and active[-1]['intercept']==v['H']['regret']
    print('fee cuts',d,[float(z) for z in nodes],float(results['fixed_price']),flush=True)
    return results

def balanced():
    ps=[population({x:Q('.5'),y:Q('.5')}) for x in Z if x[2]==0 for y in Z if y[2]==1]
    out={}
    for j,goal in zip(rights,['.252376112','.25217922128','.25340451872']):
        vs=[oracle(j,p) for p in ps]
        for p,v in zip(ps,vs):
            assert v==verify.value(j,[(one,p[0],source(p))])
        assert max(vs)==Q(goal)<Q('.254')
        assert vs[3]==vs[12]==max(vs)
        assert verify.value(j,[(Q('.5'),p[0],source(p)) for p in [ps[3],ps[12]]])==0
        out[j]=[dict(**clean(p),value=v) for p,v in zip(ps,vs)]
    return out

def main():
    examples=[]
    for p,vals,tr in verify.examples():
        P=law(Q('.5'),{tuple(map(int,z)):m for z,m in p.items()})
        assert vals==optimize('AH',tape(P),True)
        examples.append(dict(**clean(P),action_values=vals,policy=tr))
    data=dict(reversal=examples,balanced=balanced(),profiles={})
    for d in [zero,Q('.05'),Q('.25'),Q('.5'),one]:
        data['profiles'][str(d)]=fee_table(d)
    assert data['profiles']['1/2']['fixed']['H']['regret']==Q(333049,374900)
    for key,v in data['profiles'].items():
        for j in rights:
            assert v['fixed'][j]['regret']==v['fixed']['H']['regret'] if Q(key)>=Q('.5') else True
    (HERE/'results').mkdir(exist_ok=True)
    (HERE/'results'/'certificates.json').write_text(json.dumps(data,indent=2,sort_keys=True,default=str)+'\n')
if __name__=='__main__': main()

