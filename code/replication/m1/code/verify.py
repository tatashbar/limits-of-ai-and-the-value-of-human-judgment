"""Reproduce the exact population calculations, audit designs, and sampling tests."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from dataclasses import replace,asdict
from functools import lru_cache
import json
from bounds import Model,dec,pooled
from binomial_audit import test_sizes
import reconstruct

root=Path(__file__).resolve().parents[1]
out=root/'results'
out.mkdir(exist_ok=True)
def save(name,obj):
    (out/(name+'.json')).write_text(json.dumps(obj,default=dec,indent=2,sort_keys=True)+'\n')
def pct(*a):return [F(x,100) for x in a]
def dot(v,w):return sum(x*y for x,y in zip(v,w))
def reduce_rows(raw):
    """Rational row reduction. Last column holds the right-hand side."""
    rows=[list(map(F,v))+[F(k)] for v,k in raw]
    i=0
    for j in range(4):
        p=next((l for l in range(i,len(rows)) if rows[l][j]),None)
        if p is None:continue
        rows[i],rows[p]=rows[p],rows[i]
        rows[i]=[x/rows[i][j] for x in rows[i]]
        for h in range(len(rows)):
            if h!=i and rows[h][j]:
                rows[h]=[x-rows[h][j]*y for x,y in zip(rows[h],rows[i])]
        i+=1
    assert all(not any(r) for r in rows[i:])
    return [(tuple(r[:4]),r[4]) for r in rows[:i]]

@lru_cache(None)
def basis(rows):
    # Solve a candidate active set, rejecting rank deficiency.
    a=[list(map(F,v))+[F(k)] for v,k in rows]
    for j in range(4):
        p=next((l for l in range(j,4) if a[l][j]),None)
        if p is None:return None
        a[p],a[j]=a[j],a[p]
        a[j]=[x/a[j][j] for x in a[j]]
        for h in range(4):
            if h!=j and a[h][j]:
                a[h]=[x-a[h][j]*y for x,y in zip(a[h],a[j])]
    return tuple(r[4] for r in a)

def extrema(m,eq=()):
    hs=m.halfspaces()
    E=reduce_rows(eq)
    vs=set()
    for active in combinations(hs,4-len(E)):
        x=basis(tuple(E)+active)
        if x is not None and all(dot(row,x)<=v for row,v in hs):vs.add(x)
    if not vs:return None
    res=sorted((m.witness(v) for v in sorted(vs)),key=lambda z:z['W'])
    return dict(n_vertices=len(vs),low=res[0],high=res[-1],W=[res[0]['W'],res[-1]['W']])

def check(m):
    p=m.solve()
    direct=extrema(m)
    if p['status']=='inconsistent':
        assert direct is None
        return p
    assert p['W']==direct['W']
    assert m.lower(m.intervals()['R'][1])==p['W'][0]
    for r in set(m.intervals()['R'])|{v for seg in m.segments() for v in seg[:2]}:
        assert extrema(m,[((0,0,0,1),r)])['W'][0]==m.lower(r)
        assert (m.lower(r)>=0)==(r<=m.cutoff())
    p.update(vertices=direct['n_vertices'],segments=m.segments())
    return p

m=Model(**json.loads((root/'example.json').read_text()))
m2=replace(m,u='.50',z='.30',e='.05',lo='.50',hi='.70',d1='.18',d0='.04',
           f1='.02',f0='.30',G='.50',L=1,H='.50',K='.50')
cases={'main':m,'second':m2,'badge_exact':replace(m,e=0),
       'unscreened':replace(m,tA=0,tF=1),'obedience':replace(m,tA='.70',tF='.70'),
       'no_timely':replace(m,d1=0,d0=0),'late_successes':replace(m,f0='.28'),
       'perfect_signal':replace(m,tA=1,tF=0,d0=0),
       'complete_veto':replace(m,u=0,z=0,d1=0,d0=0,tA=0,tF=1),
       'forced_delivery':replace(m,u=1,z=1,e=0,tA=0,tF=1),
       'full_release':replace(m,d1='.33',d0='.07',e=0,f1='.12',f0='.28'),
       'inconsistent':replace(m,d1='.49')}
scenarios={k:dict(inputs=asdict(v),result=check(v)) for k,v in cases.items()}
assert scenarios['main']['result']['W']==pct(-27,60) and m.cutoff()==F(11,80)
assert scenarios['inconsistent']['result']['status']=='inconsistent'
assert scenarios['full_release']['result']['W']==pct(30,30)
save('scenarios',scenarios)

# All exact measurement bundles at one truth, plus the uniform row-span test.
fees=dict(A=1,X=2,R=3,Q=3,B=2,J=4,T=8)
vectors=dict(A=(1,0,0,0),X=(0,1,0,0),R=(0,0,0,1),Q=(0,0,1,1),
             B=(0,0,1,0),J=(-2,3,0,0),T=(-2,3,0,-2))
truth=pct(40,33,50,12)
assert all(dot(v,truth)<b for v,b in m.halfspaces())
allsets={}
for k in range(8):
    for sel in combinations(fees,k):
        key=''.join(sel)
        eq=[(vectors[j],dot(vectors[j],truth)) for j in sel]
        vals=extrema(m,eq)
        rank=len(reduce_rows(eq))
        span=len(reduce_rows(eq+[(vectors['T'],dot(vectors['T'],truth))]))==rank
        assert (vals['W'][0]==vals['W'][1])==span
        vals.update(cost=sum(fees[t] for t in sel),uniform=span,positive=vals['W'][0]>0,
                    nonharm=vals['W'][0]>=0)
        allsets[key]=vals
def frontier(criterion):
    return sorted([s for s,z in allsets.items() if z[criterion] and
                   all(not allsets[s.replace(k,'')][criterion] for k in s)],
                  key=lambda s:(allsets[s]['cost'],s))
frontiers={k:frontier(k) for k in ['positive','nonharm','uniform']}
assert set(frontiers['uniform'])=={'AXR','RJ','AXQB','QBJ','T'}
assert set(frontiers['positive'])=={'AX','R','J','QB','XQ','T'}
assert frontiers['positive']==frontiers['nonharm']
save('designs',dict(reading=m.witness(truth),fees=fees,minimal=frontiers,designs=allsets))
eq=[(vectors[k],F(v,100)) for k,v in zip('AXQ',[40,30,70])]
paired=extrema(m,eq)
assert paired['W']==pct(-5,5)
save('paired',paired)
# Independent integer six-cell reconstruction, with comparisons to the continuous calculation.
grid={'denominator':100,'scope':'100-case enumeration, monetary design costs unscaled',
      'main':reconstruct.extrema(reconstruct.economies()),
      'unscreened':reconstruct.extrema(reconstruct.economies(screen=False)),
      'badge_exact':reconstruct.extrema(reconstruct.economies(badge_error=0)),
      'paired':reconstruct.extrema(reconstruct.economies(paired=True)),
      'ex_post':reconstruct.certify()}
for k in ['main','unscreened','badge_exact','paired']:
    val=paired if k=='paired' else scenarios[k]['result']
    assert pct(*grid[k]['range'])==val['W']
assert {''.join(x['design']) for x in grid['ex_post']['minimal']}==set(frontiers['positive'])
for d in grid['ex_post']['minimal']:
    k=''.join(d['design'])
    assert F(d['lower'],100)==allsets[k]['low']['W']
    for t,ex in d['deletion_witnesses'].items():
        assert F(ex['welfare'],100)==allsets[k.replace(t,'')]['low']['W']
save('reconstruction',grid)
# Binary calibration.
q,a=pct(75,50)
binary={}
for key,x in [('lower',max(0,q+a-1)),('upper',min(q,a)),('monotone',q*a)]:
    binary[key]=dict(cells=[[x,q-x],[a-x,1-q-a+x]],W=3*x-2*a)
assert [x['W'] for x in binary.values()]==[F(-1,4),F(1,2),F(1,8)]
binary['positive_threshold']=2*a/3
save('binary',binary)
# Pooled audit. Cross-check the sorted-slope rule by enumerating all 1D knots.
p1,p2=pct(60,40)
curve=pooled([m,m2],[p1,p2])
def fixed(cap):
    r1={v for l,h,s in m.segments() for v in (l,h)}
    r1|={(cap-p2*v)/p1 for l,h,s in m2.segments() for v in (l,h)}
    l1,h1=m.intervals()['R'];l2,h2=m2.intervals()['R']
    return min(p1*m.lower(x)+p2*m2.lower((cap-p1*x)/p2)
               for x in r1 if l1<=x<=h1 and l2<=(cap-p1*x)/p2<=h2)
for row in curve:assert fixed(row['cap'])==row['W']
cap=F(152,1000)
separated=p1*m.lower(F(12,100))+p2*m2.lower(F(20,100))
assert fixed(cap)==F(-38,1000) and separated==F(28,1000)
assert fixed(F(133,1000))==0
mixed=[p1*x+p2*y for x,y in zip(m.solve()['W'],m2.solve()['W'])]
save('pooling',dict(baseline=mixed,segments=curve,pooled=fixed(cap),separate=separated,
                     cap=cap,zero=F(133,1000)))
ledger=[]
for path,tpoor,tother in [('R1',3,0),('R0',0,1),('F1',1,1),('F0',3,0)]:
    p,o,f=tpoor-2,tother-2,4-tpoor-tother
    ledger.append(dict(path=path,poor=p,others=o,treasury=f,exclusion=F(3-tpoor,3),
                       welfare=2*p+o+f,second=F(3,2)*p+o+f))
assert [l['welfare'] for l in ledger]==[1,-2,-1,1]
assert [l['second'] for l in ledger]==[F(1,2),-1,F(-1,2),F(1,2)]
save('subsidy',ledger)
stats=test_sizes(m.cutoff()/m.b,F(3,10))
assert [s['n'] for s in stats['sizes'][:3]]==[707,1188,2397]
save('sampling',stats)
print('PASS: structural formula, vertices, 128 audit designs, independent grid,')
print('      paired economies, calibration, pooling, fiscal ledger, binomial tests.')
print('Minimal designs:',frontiers)
for k in sorted(set(sum(frontiers.values(),[]))):
    print(k,allsets[k]['cost'],[str(x) for x in allsets[k]['W']])
for k,s in scenarios.items():print(k,[str(x) for x in s['result'].get('W',[])])
print(curve)

# Static comparison, one binary audit of an independent historical refusal.
vals=[paired['low'],paired['high']]
prob=[(m.b-v['r'])/m.b for v in vals]
fee=F(1,500)
gross=[z['W']*p for p,z in zip(prob,vals)]
net=[z-fee for z in gross]
assert sum(z['W'] for z in vals)==0
post=[prob[1]/sum(prob),(1-prob[1])/(2-sum(prob))]
assert post==[F(4,7),F(4,9)] and sum(net)/2==F(9,8000)
assert net==[F(-83,4000),F(23,1000)]
# Removing the vote in a fixed environment.
vote=m.G*F(45,100)-m.L*F(15,100)+m.K*F(25,100)-m.H*F(15,100)-m.cost
compel=m.G*F(60,100)-m.L*F(40,100)-m.cost
assert [vote,compel]==pct(20,-25)
prices={k:[z-F(allsets[k]['cost'],100) for z in allsets[k]['W']] for k in ['R','AX']}
assert prices['R']==pct(4,43) and prices['AX']==pct(-1,37)
assert m.b-m.cutoff()==F(21,80)
save('comparisons',dict(offline_imputation=F(30,100)-2*F(10,100)-m.cost,
    prob_good_F=prob,posterior_plus=post,one_audit=net,mean=sum(net)/2,
    gross_mean=sum(gross)/2,with_vote=vote,compelled=compel,charged_intervals=prices))
print('PASS: value of one external observation, veto change, charged audit prices.')
