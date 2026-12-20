"""Generate the published exact diagnostics and complementary regions."""
from regions import *
from ledger import assess,ledger
from pathlib import Path
import recheck,json

results=Path(__file__).resolve().parent/'results'
results.mkdir(exist_ok=True)

def write(name,data):
    (results/(name+'.json')).write_text(json.dumps(data,default=str,sort_keys=True,indent=1)+'\n')

def checks(m=base,pi=uniform):
    vals={}
    for j in offices:
        a=assess(m,j,pi)
        s=menu(m,j,pi)
        t=recheck.first(j,pi,m.budget,m.T,stale=m.stale)
        assert {k.replace('-',''):v for k,v in s.items()}==t
        vals[j]=dict(**a,first_actions=s)
    return vals

def controls():
    q=checks()
    assert [x['value'] for x in q.values()]==[F('.332'),F('.452'),F('.6002016')]
    for j,detect,alarm in zip(offices,['.60','.48','.792'],['.15','0','.054']):
        a,b,c=q[j]['conditional']
        assert (b['correct']+c['correct'])/2==F(detect) and a['false_alarm']==F(alarm)
    budget={str(i):checks(replace(base,budget=i)) for i in range(22)}
    # Full budget range for the three-date charter. More money cannot fund a
    # fourth date. No chargeable path costs over 21 with this clock.
    for j in offices:
        assert budget['21'][j]['value']==solve(replace(base,budget=100),j)['value']
        for b in range(21):
            assert budget[str(b)][j]['value']<=budget[str(b+1)][j]['value']
    deadline={str(i):checks(replace(base,T=i)) for i in range(5)}
    variants={}
    for label,params in {
        'free_switch':dict(hand=0,lag=0,conflict=0),'zero_lag':dict(lag=0),
        'slow':dict(lag=2),'same':dict(outsourceS=0,outsourceL=0),
        'waiver':dict(waive_null=True,budget=9),'exact_file':dict(match=F(1),stale=zero),
        'no_file':dict(stale=F(1)),'free_screen':dict(feeS=0),
        'perfect_check':dict(high=F(1)),'no_contact':dict(reach=zero),
        'forced':dict(forced=True),'forced6':dict(forced=True,budget=6),
        'forced7':dict(forced=True,budget=7),'forced2dates':dict(forced=True,T=2)
    }.items():
        m=replace(base,**params)
        variants[label]={j:assess(m,j) if build(m,j) else None for j in offices}
    assert len(set(z['value'] for z in variants['same'].values()))==1
    assert variants['waiver']['AH']['value']==q['AH']['value']
    assert variants['forced']['AH']['value']==F('.5424608')
    assert variants['forced6']['AH'] is None and variants['forced2dates']['AH'] is None
    assert variants['slow']['AH']['value']==q['H']['value']
    # Labels have no argument in the kernels apart from the service menu.
    variants['swap']={j:dict(q[k],assigned=j) for j,k in zip(offices,('H','A','AH'))}
    source=results.parents[1]/'r2'/'results'/'sensitivity.json'
    old=json.loads(source.read_text())['controls']
    restore={j:F(old[j]['prior_value']) for j in offices}
    assert list(restore.values())==list(map(F,['.252376112','.25217922128','.25340451872']))
    wrong={}
    for g in (0,1):
        m=replace(base,match=F(1),stale=F(g))
        law=(F('.6'),zero,F('.4'))
        wrong[str(g)]={str(i):{j:assess(replace(m,budget=i),j,law) for j in offices}
                       for i in (0,1,2,3,4,5,6,10,12,13,15)}
    assert wrong['0']['2']['AH']['value']==F('.94')
    assert wrong['1']['4']['AH']['value']==F('.716098475')
    assert wrong['1']['6']['AH']['value']==F('.8078096')
    write('workflows',dict(base=q,budget=budget,deadline=deadline,variants=variants,
        wrong=wrong,disclosure_control=restore))
    print('PASS budgets 0..21, deadlines 0..4, first-action checks and crossed technologies')

def incentive():
    # q in [1/4,1/3). Scores are degree <=2, including participation.
    points=[F(1,4)+F(i,36) for i in range(3)]
    coeff=[(1,0,0),(F(-5,4),3,F(-3,4)),(1,-3,3)]
    certificate={}
    for j,limit in zip(offices,[F('.332'),F('.276'),F(11112236609,24000000000)]):
        root=columns(j,[(replace(base,high=x),uniform) for x in points])
        restricted=(root[0],{k:t for k,t in root[1].items() if not(j=='H' and k=='U+')})
        proof=[opt(restricted,v) for v in coeff]
        assert all(y[0]==limit and all(t==limit for t in y[1]) for y in proof)
        if j=='H':
            u=({},dict([('U+',root[1]['U+'])]))
            poly=tuple(F('.64')*(F('.6')+(F('.25')-F('.15')*x)*(2*x-1))-F('.06') for x in points)
            assert all(opt(u,v)[0]==dot(v,poly) for v in coeff)
            certificate['high_open']=poly
        certificate[j]=proof
        assert solve(replace(base,high=third),j)['value']==solve(replace(base,high=F(1)),j)['value']==solve(base,j)['value']
    write('incentive',dict(nodes=points,weights=coeff,certificate=certificate))
    print('PASS signed Bernstein scores on the open incentive branch, truthful tie and perfect verification')


def parametric():
    env={name:comparison(laws) for name,laws in settings().items()}
    for name,root in [('new',F(2455269,3200759)),('stale',F(223991,239616)),('reach',F(625275,2859142))]:
        v=env[name]
        assert any(row[0]==root for row in v['nodes'])
        for x,a,h,k,gain in v['nodes']:
            assert (gain>0)==(x>root if name=='reach' else x<root)
            if name!='reach':
                for j,test in zip(offices,[a,h,k]):
                    pi=prior(x) if name=='new' else uniform
                    gamma=base.stale if name=='new' else x
                    assert recheck.best(j,pi,stale=gamma)==test
        for j,c in v['curves'].items():
            for lo,hi,vec,t in c:
                mid=(lo+hi)/2
                if name=='new':model,p=base,prior(mid)
                else:model,p=replace(base,**{name:mid}),uniform
                a=ledger(model,j,t)
                assert dot([r['net'] for r in a],p)==line(vec,mid)==solve(model,j,p)['value']
        summary(name,v)
    write('regions',env)
    print('PASS exact affine intervals and implementing policies')

if __name__=='__main__':
    controls()
    incentive()
    parametric()
