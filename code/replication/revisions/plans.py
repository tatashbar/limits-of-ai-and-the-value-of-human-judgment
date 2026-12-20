"""Two transported causes, exact commitment and regret solver."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'discovery'))
from renew import *
from discovery import build,base,offices,first,game,plus,dot,D
from regions import opt,line
from itertools import product
half=F(1,2)

@lru_cache(None)
def tree(office,B=9,T=3):
    def keep(node):
        ends,more,prob,t,wallet,*_=node
        nxt={a:{o:keep(child) for o,(_,child,*_) in branch.items()} for a,branch in more.items()
             if a!='G' and not a.startswith('Q2')}
        return prob[:2],D**t,F(B-wallet,100),nxt
    return keep(build(replace(base,budget=B,T=T),office))

def items(m):
    if isinstance(m,tuple):
        return {'O':('O',fixed),**{j+'_'+tag:(j,policies[tag]) for tag in m for j in ('R','F')}}
    return {j:(j,m) for j in ('O','R','F')}

def score(m,metric='net'):
    return {label:tuple(flow(r,j,b)[metric] for b in (0,1)) for label,(j,r) in items(m).items()}

def rows(office,m=safe,B=9,T=3,metric='net',premium=Z):
    prices=score(m,metric)
    def visit(node,local=False):
        prob,k,fee,more=node
        bill=fee+premium*local if metric=='net' else Z
        ends={j:tuple(x*(k*w-bill) for x,w in zip(prob,v)) for j,v in prices.items()}
        tests={a:{o:((Z,Z),visit(child,local or a[0] in 'UQ')) for o,child in branch.items()}
               for a,branch in more.items()}
        return ends,tests
    return visit(tree(office,B,T))

def account(office,plan,m=safe,B=9,T=3,premium=Z):
    def visit(node,plan,local=False):
        prob,k,fee,more=node
        if isinstance(plan,str):
            result=[]
            for b in (0,1):
                j,charter=items(m)[plan]
                z=scale(flow(charter,j,b),k)
                bill=fee+premium*local
                z['treasury']-=bill
                z['net']-=bill
                z['research']=bill
                z['investigations']=int(local)
                result.append(scale(z,prob[b]))
            return result
        a=first(plan)
        return [total(seq) for seq in zip(*(visit(child,plan[a][o],local or a[0] in 'UQ')
                  for o,child in more[a].items()))]
    a=visit(tree(office,B,T),plan)
    for z in a:
        assert z['net']==2*z['eligible']+z['other']+z['treasury']
        assert z['adoption']==z['coverage']+z['excluded']
    return a

def expected(v,t):
    return t*v[0]+(1-t)*v[1]
def mixledger(a,t):
    return add(scale(a[0],t),scale(a[1],1-t))

def bayes(j,m=safe,t=half,B=9,T=3,metric='net',premium=Z):
    root=rows(j,m,B,T,metric,premium)
    value,v,plan=opt(root,(t,1-t))
    ledger=account(j,plan,m,B,T,premium)
    assert tuple(z[metric] for z in ledger)==v
    return dict(value=value,vector=v,tree=plan,groups=ledger,average=mixledger(ledger,t))

def solve(m=safe,B=9,T=3,lo=Z,hi=I,premium=Z):
    assert 0<=lo<=hi<=1 and premium>=0
    ts=sorted({lo,hi})
    roots={j:rows(j,m,B,T,premium=premium) for j in offices}
    oracle={j:[opt(root,(t,1-t))[0] for t in ts] for j,root in roots.items()}
    upper=list(map(max,zip(*oracle.values())))
    def minimax(allowed,own=False):
        benchmark=oracle[allowed[0]] if own else upper
        plans=[(allowed[0],(Z,Z),'O')]
        shift=1+max(benchmark)+max(abs(x) for v in score(m).values() for x in v)+premium+B
        matrix=[[shift-v for v in benchmark]]
        while True:
            weights,mu,v=game(matrix)
            t=dot(ts,mu)
            best,j=max(((opt(roots[j],(t,1-t)),j) for j in allowed),key=lambda a:a[0][0])
            val,vec,plan=best
            lower=dot(benchmark,mu)-val
            assert shift-v>=lower
            if shift-v==lower:break
            row=[shift+expected(vec,x)-y for x,y in zip(ts,benchmark)]
            assert row not in matrix
            matrix.append(row)
            plans.append((j,vec,plan))
        active=[(w,j,u,p) for w,(j,u,p) in zip(weights,plans) if w]
        a=[tuple(scale(s,w) for s in account(j,p,m,B,T,premium)) for w,j,u,p in active]
        groups=[total(seq) for seq in zip(*a)]
        payoff=[z['net'] for z in groups]
        pay=[expected(payoff,x) for x in ts]
        assert max(b-y for b,y in zip(benchmark,pay))==lower
        return dict(regret=lower,floor=min(pay),pay=pay,vector=payoff,adverse=mu,prior=t,
                    plans=active,groups=groups,average=mixledger(groups,half))
    common={j:minimax([j]) for j in offices}
    within={j:minimax([j],True) if oracle[j]!=upper else common[j] for j in offices}
    standalone=minimax(['A','H'])
    alloff=minimax(offices)
    assert alloff['regret']==common['AH']['regret']
    return dict(ts=ts,oracle=oracle,common=common,within=within,standalone=standalone,lottery=alloff)

def show(x):
    for j,z in list(x['common'].items())+[('L',x['standalone'])]:
        print(j,*[round(float(z[k]),6) for k in ['floor','regret','prior']],[(round(float(w),5),j,first(p)) for w,j,u,p in z['plans']])
if __name__=='__main__':
    for B in (6,7,9,10):
        for name,m in policies.items():
            print(B,name)
            show(solve(m,B))
            for j in offices:
                z=bayes(j,m,B=B)
                print(j,float(z['value']),first(z['tree']),end='  ')
            print()

