"""Recreate the renewal and report-design tables with exact rational scores."""
from boundary import *
import json
out=Path(__file__).resolve().parent/'results'
out.mkdir(exist_ok=True)
def write(stem,x):
    (out/(stem+'.json')).write_text(json.dumps(x,sort_keys=True,indent=1,default=str)+'\n')
P=F(1,5)
free=tuple(policies)
def repeated():
    detail={}
    for key,m in list(policies.items())+[('delay',replace(safe,d=1)),('small_gain',replace(safe,g=F('.38'))),
           ('small_late',replace(safe,g=F('.38'),d=1))]:
        detail[key]={}
        for j in ('R','F'):
            z=[flow(m,j,b) for b in range(2)]
            detail[key][j]=dict(rows=z,average=mixledger(z,half),
                    transition=[transition(m,j,b) for b in range(2)])
    for rho in (Z,half,I):
        p=F(1,5)
        both=p*p+rho*p*(1-p)
        sharing={}
        for j,b in product('RF',(0,1)):
            new=flow(replace(safe,s=1-both),j,b)
            once=add(scale(flow(replace(safe,s=I),j,b),1-both),scale(flow(replace(safe,s=Z),j,b),both))
            sharing[j+str(b)]=dict(fresh=new,persistent=once)
        detail['error_'+str(rho)]=sharing
    D0=safe.beta
    star=safe.a*D0*(1/(1-D0)-safe.kappa)
    assert star==F('4.455')
    for j,b in product('RF',(0,1)):
        for r in (Z,half,I):
            tie=replace(safe,c=star,r=r)
            assert flow(tie,j,b)['net']==flow(fast,j,b)['net']
            assert flow(replace(tie,c=Z,a=Z),j,b)['net']==flow(fast,j,b)['net']
            assert flow(replace(tie,c=Z,a=I),j,b)['net']>=flow(fast,j,b)['net']
    detail['limit']=star
    write('renewal',detail)
    print('PASS renewal, shared shocks, delay, perfect, null and break-even audits')

def markets():
    outdata={}
    for tag,m in [*policies.items(),('choice',free)]:
        data={}
        for fee in (Z,P):
            u=solve(m,premium=fee)
            prior={j:bayes(j,m,premium=fee) for j in offices}
            data[str(fee)]=dict(game=u,prior=prior)
        data['no_research']=solve(m,B=0,premium=P)
        data['approval']=bayes('AH',m,metric='firstvote',premium=P)
        assert data['approval']['value']==F('.6')
        assert first(data['approval']['tree']).startswith('R')
        outdata[tag]=data
    ref=json.loads((out.parents[1]/'discovery'/'results'/'workflows.json').read_text())
    control=ref['disclosure_control']
    assert F(control['AH'])-F(control['A'])==F('.00102840672')
    outdata['pilot_control']=control
    for tag in ('fixed','choice'):
        z=outdata[tag]['1/5']['game']['common']['AH']
        assert z['floor']==1-z['regret']
        who='Q0+' if tag=='fixed' else 'S'
        assert all(first(t)==who for w,j,u,t in z['plans'])
    assert outdata['fixed']['1/5']['game']['standalone']['regret']>outdata['fixed']['1/5']['game']['common']['AH']['regret']
    write('choice',outdata)
    print('PASS informed standards, approval, pilot margin, five charters and conditional choice')

def audits():
    thresholds={k:cutoff(v) for k,v in [('fixed',fixed),('choice',free)]}
    assert thresholds['fixed']['price']==F(10740564421501,15921917187500)
    assert thresholds['choice']['price']==F(62366371594431987,368417327406250000)
    write('premiums',thresholds)
    h=hull(free,P)
    assert len(h)==10
    basegap=gap(h,Z,I)[0]
    intervals={}
    for eps in [Z,F('.05'),F('.10'),F('.25'),half]:
        a,b,l,u=partition(h,eps)
        assert b-a==F(1,2**44) and 0<=u-l<F(1,10**11)
        intervals[str(eps)]=dict(cut=[a,b],loss=[l,u],price=[basegap-u,basegap-l])
    games={}
    for tau in [half,F('.41923')]:
        for sign,(l,r) in zip(('low','high'),((Z,tau),(tau,I))):
            k=solve(free,lo=l,hi=r,premium=P)
            z=k['common']['AH']
            assert gap(h,l,r)[0]==z['regret']
            if sign=='low':
                assert z['regret']<k['standalone']['regret']
            else:assert z['regret']==k['common']['A']['regret']
            games[str(tau)+'_'+sign]=k
    # Moving the implemented cut by at most one millionth leaves a small gap.
    assert max(v['common']['AH']['regret'] for k,v in games.items()
               if k.startswith('41923/'))-intervals['0']['loss'][0] < F(1,10**7)
    write('audit',dict(pieces=h,price=P,baseline=basegap,bounds=intervals,games=games))
    print('PASS prices, complete prior envelope and 44-step audit certificates')
if __name__=='__main__':
    repeated()
    markets()
    audits()

