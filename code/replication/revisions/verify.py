"""Additional endpoint and robustness checks using the saved answers."""
from generate import *
def exact(name):
    return json.loads((out/(name+'.json')).read_text())
def check(game_data,m,fee,B=9):
    ts=list(map(F,game_data['ts']))
    roots={j:rows(j,m,B,premium=fee) for j in offices}
    oracle={j:[opt(root,(t,1-t))[0] for t in ts] for j,root in roots.items()}
    common=list(map(max,zip(*oracle.values())))
    for lab in ('common','within','lottery','standalone'):
        targets=game_data[lab] if lab in ('common','within') else {lab:game_data[lab]}
        for j,v in targets.items():
            bench=oracle[j] if lab=='within' else common
            classlist=offices if j=='lottery' else offices[:2] if j=='standalone' else [j]
            mu=list(map(F,v['adverse']))
            assert sum(mu)==1 and min(mu)>=0
            t=dot(ts,mu)
            ub=max(opt(roots[k],(t,1-t))[0] for k in classlist)
            mix=[Z,Z]
            mass=Z
            for w,k,pay,tree0 in v['plans']:
                vec=tuple(map(F,pay))
                assert k in classlist and F(w)>0
                assert opt(roots[k],(t,1-t),tree0)[:2]==(ub,vec)
                mix=plus(mix,tuple(F(w)*x for x in vec))
                mass+=F(w)
            assert mass==1 and list(mix)==list(map(F,v['vector']))
            losses=[x-expected(mix,u) for x,u in zip(bench,ts)]
            assert max(losses)==F(v['regret'])==dot(bench,mu)-ub
            assert min(expected(mix,u) for u in ts)==F(v['floor'])
def main():
    a=exact('choice')
    b=exact('audit')
    for key,m in [*policies.items(),('choice',free)]:
        for fee in (Z,P):
            check(a[key][str(fee)]['game'],m,fee)
        check(a[key]['no_research'],m,P,0)
    for x in b['games'].values():
        check(x,free,P)
    print('PASS 22 exported games, 176 primal and dual certificates')
    # On the horizontal interval in Theorem 30, screen-first is strictly inferior
    # to Q0+ in the fixed charter. Achieving plans are identical at both ends.
    for fee in (F('.17'),P):
        q=solve(fixed,premium=fee)
        z=q['common']['AH']
        t=z['prior']
        node=rows('AH',fixed,premium=fee)
        w=(t,1-t)
        assert all(first(tr)=='Q0+' for _,_,_,tr in z['plans'])
        assert z['plans'][0][0]==F(1000000,5262419)
        assert z['floor']==F(a['fixed']['0']['game']['common']['AH']['floor'])-fee
        assert z['floor']>q['standalone']['floor']==F('.8236')-fee
        assert q['standalone']['prior']==half
        rivals=[opt((node[0],{k:r}),w)[0] for k,r in node[1].items() if k!='Q0+']
        assert z['floor']-max(rivals)>F('.0018')
    for m,label in [(fixed,'fixed'),(free,'choice')]:
        cut=exact('premiums')[label]
        t=F(cut['prior'])
        price=F(cut['price'])
        root=rows('AH',m,premium=price)
        v=opt(root,(t,1-t))[0]
        assert v==F(cut['value'])
        assert opt(root,(t,1-t),cut['steps'][-2][-1])[0]==v
        assert solve(m,premium=price)['common']['AH']['floor']==v
        if label=='choice':assert max(dot((t,1-t),p) for p in root[0].values())<v
    assert max(min(score(m)['R']) for m in policies.values())==min(score(safe)['R'])
    variants={}
    for label,menu,reference in [('without_recovery',('fixed','slow','fast'),'fixed'),
                                  ('only_fast_recovery',('fixed','guard'),'choice')]:
        u=solve(menu,premium=P)
        f=cutoff(menu)
        for j in offices:
            assert u['common'][j]['floor']==F(a[reference]['1/5']['game']['common'][j]['floor'])
        assert f['price']==F(exact('premiums')[reference]['price'])
        variants[label]=dict(game=u,bound=f)
    write('ablation',variants)
    print('PASS strict inquiry-first interval, pricing equalities, best approval tie')
if __name__=='__main__':main()

