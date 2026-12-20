"""Exact robust decisions, historical restrictions and the stale-index threshold."""
from regions import *
from ledger import ledger
from generate import write
from itertools import permutations

def determinant(rows):
    a,b,c=rows
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+
            a[2]*(b[0]*c[1]-b[1]*c[0]))
def report(label,q):
    for j in offices:
        z=q['common'][j]
        print(label,j,*[float(w) for w in [z['regret'],q['within'][j]['regret'],z['floor']]])
    print('standalone lottery',float(q['standalone']['regret']))
    assert q['lottery']['regret']==q['common']['AH']['regret']

def case(lo=0,hi=1,cap=1,stale=(F(1,4),)):
    models=[replace(base,stale=F(g)) for g in stale]
    ps=population(lo,hi,cap)
    r=robust_game(models,ps)
    # Carry the uniform-prior policy, independently recosted in each true law.
    r['carry']={}
    for j in offices:
        plan=solve(base,j)['tree']
        vals=[]
        for m in models:
            pay=[x['net'] for x in ledger(m,j,plan)]
            vals.extend(dot(pay,p) for p in ps)
        oracle=[max(col) for col in zip(*r['oracle'].values())]
        regret=max(v-k for v,k in zip(oracle,vals))
        assert regret>=r['common'][j]['regret']
        r['carry'][j]=dict(value=vals,regret=regret,floor=min(vals))
    return r

def main():
    fixed=case()
    capcut=F(1092561961,1204112404)
    zero_case=case(stale=(zero,))
    quarter=case(stale=(zero,F(1,4)))
    full=case(stale=(zero,F(1)))
    q={'fixed':fixed,'zero':zero_case,'quarter':quarter,'full':full,
       'linked':case(third,third),'low':case(0,F(1,2)),'high':case(F(1,2),1),
       'band':case(F(1,4),F(1,2),third,(zero,F(1,2)))}
    for k,z in q.items():report(k,z)
    # Original pure states appear in reverse order 2,1,0.
    H=fixed['common']['H']
    y=tuple(H['adverse'])
    h=H['regret']
    assert h==quarter['standalone']['regret']==full['common']['AH']['regret']
    assert quarter['common']['AH']['regret']<zero_case['standalone']['regret']
    oracle=(F('.95'),F(1),F(1))
    assert H['pay']==[x-h for x in oracle] and min(y)>0
    witness=[]
    for w,j,v,t in H['plans']:
        assert w>0 and "'S'" not in str(t) and dot(y,v)==dot(y,H['pay'])
        witness.append(v)
    assert len(witness)==3
    v0,v1,v2=witness
    det=determinant([(F(1),)*3,tuple(a-b for a,b in zip(v1,v0)),
                     tuple(a-b for a,b in zip(v2,v0))])
    assert det
    def paired(c):
        return columns('AH',[(replace(base,stale=g),p) for g,p in zip((c,c,zero),population())])
    # The only additional filing plan needed for strictness.
    C={'U+':{'miss':{'S':{'0':'O','1':'F','2':'R2'}},'refuse':'O',
             **{s+str(i):x for i,x in enumerate(files) for s in 'pv'}}}
    u=dot(y,H['pay'])
    v=opt(paired(0),y,C)
    z=opt(paired(1),y,C)
    assert v[1][0]>z[1][0] and v[1][1]>z[1][1]
    # At b=0 fresh screen gives more false alarms than stale.
    pure=columns('AH',[(replace(base,stale=F(1)),p) for p in population()])
    assert v[1][2]<opt(pure,y,C)[1][2]
    assert (v[0]-u)/(v[0]-z[0])==capcut
    root=paired(capcut)
    assert opt(root,y)[0]==opt(root,y,C)[0]==u
    q['cutoff']=dict(cap=capcut,mass=y,regret=h,test=C,value0=v[0],value1=z[0],best=u,det=det)
    print('PASS cap, active H independence and exact tie',capcut)
    write('robust',q)

if __name__=='__main__':main()

