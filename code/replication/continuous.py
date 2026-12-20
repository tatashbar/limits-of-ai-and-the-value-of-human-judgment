"""Worst regret for a continuous mix of local institutional regimes.
Two evidence dates and one final filing. Due items retain their pilot regime.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import comb
import json

root = Path(__file__).resolve().parent
def read(name):
    return json.loads((root/'m3'/'results'/(name+'.json')).read_text())

def conditional_return(plan, regimes, modes):
    def eval_tree(tree, age, k, due, used):
        if isinstance(tree,str):
            return k*(2*regimes[2]-1)*dict(R=1,F=-1,O=0)[tree]
        assert age in (0,1) and len(tree)==1
        i=regimes[age]
        a,cont=next(iter(tree.items()))
        if a in ('public','plain'):
            assert not used and not due
            x=modes[a]
            flow=Q(x['field'][i])
            items=[(o,Q(p[i]),Q(c),[(l,Q(u[i]),Q(b)) for l,u,b in tail])
                   for o,p,c,tail in x['kernel']]
            used=True
        elif a=='W':
            assert due
            flow=Q(0)
            items=[('wait',1,1,[])]
        else:
            assert a in ('L','D')
            pr=[Q('.38'),Q('.62')] if a=='L' else [Q(3,8),Q(1,2)]
            flow=Q('-.05') if a=='L' else Q('-.01')
            items=[(a.lower()+s,p,1,[]) for s,p in zip('+-',(pr[i],1-pr[i]))]
        assert sum(x[1] for x in items)==1
        events = due or [('',Q(1),Q(1))]
        assert sum(y[1] for y in events)==1
        for o,p,c,tail in items:
            for l,q,f in events:
                if p*q:
                    name=o+(':'+l if l else '')
                    flow+=p*q*eval_tree(cont[name],age+1,k*Q('.96')*c*f,tail,used)
        return flow
    return eval_tree(plan,0,Q(1),[],False)

def evaluate():
    modes=read('reward')['procedures']
    offices=read('comparisons')['base']
    out={}
    for key in ('A','H','AH'):
        cert=offices[key]['minimax']
        R=Q(cert['regret'])
        x=Q(cert['weight_left'])
        def given(z):
            return sum(w*conditional_return(cert[side]['tree'],z,modes)
                       for w,side in [(x,'left'),(1-x,'right')])
        returns={''.join(map(str,z)):given(z) for z in product((0,1),repeat=3)}
        b=[sum(v for z,v in returns.items() if z.count('1')==j)/comb(3,j) for j in range(4)]
        assert b[0]==b[3]==1-R
        out[key]=dict(by_regime=returns,by_weight=b,regret=R)
    return out

def oracle(codes, office, modes, weights=None):
    """Recursion for a known distribution. The adviser never sees the bits."""
    keys=[tuple(int(j) for j in z) for z in codes]
    def run(x,h,k,pilot,due):
        slope=sum(m*(2*z[2]-1) for m,z in zip(x,keys))
        options=dict(O=Q(0),R=k*slope,F=-k*slope)
        if h==2:
            return options
        menu={'D':([-Q('.01')]*2,[('d+',('3/8','1/2'),1,[]),('d-',('5/8','1/2'),1,[])]),
              'L':([-Q('.05')]*2,[('l+',('.38','.62'),1,[]),('l-',('.62','.38'),1,[])])}
        if due:
            menu['W']=([0,0],[('wait',(1,1),1,[])])
        if pilot:
            for a in dict(A=['plain'],H=['public'],AH=['plain','public'])[office]:
                menu[a]=modes[a]['field'],modes[a]['kernel']
        for a,(r,rows) in menu.items():
            value=sum(m*Q(r[z[h]]) for m,z in zip(x,keys))
            reached=Q(0)
            for lab,lik,change,next_due in rows:
                for delayed,rel,mod in due or [('',(1,1),1)]:
                    y=[m*Q(lik[z[h]])*Q(rel[z[0]]) for m,z in zip(x,keys)]
                    reached+=sum(y)
                    if not sum(y): continue
                    k1=k*Q('.96')*Q(change)*Q(mod)
                    value+=max(run(y,h+1,k1,pilot and a not in ('public','plain'),next_due).values())
            assert reached==sum(x)
            options[a]=value
        return options
    return run(weights if weights is not None else [Q(1,len(keys))]*len(keys),0,Q(1),True,[])

def vertices():
    return [('000',),('111',),('001','110'),('010','101'),('100','011'),
            ('001','010','100'),('110','101','011')]

def distribution_check():
    modes=read('reward')['procedures']
    out=evaluate()
    for k,v in out.items():
        v['vertices']={}
        for codes in vertices():
            choices=oracle(codes,k,modes)
            B=max(choices.values())
            P=sum(v['by_regime'][s] for s in codes)/len(codes)
            v['vertices']['/'.join(codes)]=dict(oracle=B,achieved=P,regret=B-P,initial=choices)
            if len(codes)==1:
                assert B == 1 and B-P == v['regret']
            else:
                assert v['regret'] - (B-P) > Q(12,100)
                assert B == (max(oracle(('000','111'),k,modes).values()) if len(codes)==2 else Q(1,3))
        cert=read('comparisons')['base'][k]['minimax']
        p=Q(cert['least_favorable'])
        m=1-v['regret']
        assert 0 < p < 1 and 0 < m < 1
        assert v['by_regime']['001'] + v['by_regime']['000'] <= 0
        assert all(Q(a['field'][0]) <= 0 and Q(a['field'][1]) <= Q('.0049')
                   for a in (modes['plain'],modes['public']))
        def bound(d):
            return 1-(1-d)*m/(1-d+2*p*d)
        v['least_favorable']=p
        v['drift_lower_bound']={str(d):bound(d) for d in map(Q,['0','.01','.05','.1','.25','.5','1'])}
        assert bound(0)==v['regret'] < bound(Q('.01')) and bound(1)==1
        # The adversarial pair used to certify the abstention threshold.
        d=Q(11,24) if k=='A' else Q(85781,176112)
        w=[Q(1,2)*(1-d if i==t else d)*(1-d if j==t else d)
           for i,j,t in product(range(2),repeat=3)]
        scores=oracle([format(i,'03b') for i in range(8)],k,modes,w)
        assert sum(w)==1 and max(scores.values())==scores['D' if k=='A' else 'public']==0
        paired={a+b+'0/'+c+e+'1': max(oracle((a+b+'0',c+e+'1'),k,modes).values())
                for a,b,c,e in product('01',repeat=4)}
        assert max(paired.values())<Q('.254') and len(paired)==16
        v.update(abstention_threshold=d, first_action_scores=scores, balanced_pairs=paired)
        print('Common margins', k, '7 laws PASS, endpoint regret', v['regret'])
    return out

if __name__=='__main__':
    result=distribution_check()
    (root/'continuous.json').write_text(json.dumps(result,sort_keys=True,indent=2,default=str)+'\n')
