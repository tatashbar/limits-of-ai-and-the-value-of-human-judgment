#!/usr/bin/env python3
"""Exact minimax solver for any rational marginal discrepancy in [0,1].
Run python3 -B replication/drift.py 1/8 for JSON certificates on stdout.
Without arguments regenerates drift.json. Python standard library only.
"""
import json
import sys
from itertools import combinations, product
from pathlib import Path
from check_coupled8 import Q, Z, rights, expand, optimal, fixed, weighted, decimal9
from continuous import oracle, read

if not __debug__:
    raise SystemExit("The certificate checks need Python assertions.")
names = {z: ''.join(map(str,z)) for z in Z}
slope = {z: 2*z[2]-1 for z in Z}
stop = {'O':0, 'R':1, 'F':-1}


def unique_solution(matrix, rhs):
    n=len(rhs)
    a=[list(map(Q,row))+[Q(b)] for row,b in zip(matrix,rhs)]
    for i in range(n):
        pivot=next((j for j in range(i,n) if a[j][i]),None)
        if pivot is None:
            return None
        a[pivot],a[i]=a[i],a[pivot]
        a[i]=[v/a[i][i] for v in a[i]]
        for j in range(n):
            if j!=i and a[j][i]:
                a[j]=[x-a[j][i]*y for x,y in zip(a[j],a[i])]
    return tuple(r[-1] for r in a)


def laws(d):
    # At a vertex of support k, normalization and k-1 independent tight
    # marginal rows span the support. Each of two rows has either sign.
    assert 0<=d<=1
    found={}
    for k in (1,2,3):
        for support in combinations(Z,k):
            for rows in combinations((0,1),k-1):
                matrix=[[1]*k]+[[z[i]-z[2] for z in support] for i in rows]
                for rhs in product((-d,d),repeat=k-1):
                    y=unique_solution(matrix,(1,)+rhs)
                    if not y or min(y)<=0:
                        continue
                    p=dict(zip(support,y))
                    if all(abs(sum(v*(z[i]-z[2]) for z,v in p.items()))<=d for i in (0,1)):
                        assert sum(y)==1
                        found[tuple(p.items())]=p
    return list(found.values())


def response(root,p):
    # Work in unconditional units so no posterior division is needed.
    def terminal(vec):
        value=weighted(p,vec)
        return abs(value),'R' if value>=0 else 'F'
    best,tree=terminal(slope)
    for a,(reward,children) in root.items():
        branches={}
        total=weighted(p,reward)
        for lab,(first,actions) in children.items():
            value,choice=terminal(first)
            for b,(flow,leaves) in actions.items():
                cont={o:terminal(v) for o,v in leaves.items()}
                v=weighted(p,flow)+sum(t[0] for t in cont.values())
                if v>value:
                    value,choice=v,{b:{o:r[1] for o,r in cont.items()}}
            branches[lab]=choice
            total+=value
        if total>best:
            best,tree=total,{a:branches}
    vec=({z:stop[tree]*slope[z] for z in Z} if isinstance(tree,str) else fixed(root,tree))
    assert best==weighted(p,vec)==optimal(root,p)
    return tree,vec


def game(A):
    """Positive payoff matrix. Solve max sum(y) with A y <= 1, y >= 0.
    Bland's rule. Slack prices and primal coordinates give the two lotteries.
    """
    m,n=len(A),len(A[0])
    assert min(map(min,A))>0
    a=[row+[Q(j==i) for j in range(m)]+[Q(1)] for i,row in enumerate(A)]
    a.append([-Q(1)]*n+[Q(0)]*(m+1))
    basic=list(range(n,n+m))
    while True:
        c=next((j for j in range(n+m) if a[-1][j]<0),None)
        if c is None:
            break
        r=min((a[i][-1]/a[i][c],basic[i],i) for i in range(m) if a[i][c]>0)[2]
        a[r]=[v/a[r][c] for v in a[r]]
        basic[r]=c
        for i in range(m+1):
            f=a[i][c]
            if i!=r and f:
                a[i]=[v-f*w for v,w in zip(a[i],a[r])]
    t=a[-1][-1]
    x=[v/t for v in a[-1][n:-1]]
    y=[Q(0)]*n
    for i,j in enumerate(basic):
        if j<n:
            y[j]=a[i][-1]/t
    v=1/t
    assert min(x+y)>=0 and sum(x)==sum(y)==1
    assert min(sum(h*u for h,u in zip(x,col)) for col in zip(*A))==v
    assert max(sum(h*u for h,u in zip(y,row)) for row in A)==v
    return x,y,v


def solve(office,d,source,root):
    pm=[p for p,b in source]
    oracle_values=[b for p,b in source]
    # Add the highest-return feasible plan until the dual upper bound is exact.
    plans=[('O',{z:Q(0) for z in Z})]
    A=[[4-b for b in oracle_values]]
    while True:
        x,y,value=game(A)
        pbar={z:sum(w*p.get(z,0) for w,p in zip(y,pm) if w) for z in Z}
        pbar={z:v for z,v in pbar.items() if v}
        tree,vec=response(root,pbar)
        new=[4-b+weighted(p,vec) for p,b in source]
        highest=sum(v*w for v,w in zip(new,y))
        assert highest>=value
        if highest==value:
            break
        assert new not in A
        A.append(new)
        plans.append((tree,vec))
    R=4-value
    # Re-evaluate the certificate directly in the original regret coordinates.
    mixed={z:sum(w*vec[z] for w,(_,vec) in zip(x,plans) if w) for z in Z}
    assert max(b-weighted(p,mixed) for p,b in source)==R
    assert sum(w*b for w,b in zip(y,oracle_values))-optimal(root,pbar)==R
    assert (R==1)==(d >= (Q(11,24) if office=='A' else Q(85781,176112)))
    cert=read('comparisons')['base'][office]['minimax']
    R0=Q(cert['regret'])
    pi=Q(cert['least_favorable'])
    assert R>=1-(1-d)*(1-R0)/(1-d+2*d*pi)
    assert (R==R0 if d==0 else R>R0)
    return dict(regret=R,vertices=len(pm),tested_plans=len(A),
                lottery=[dict(mass=w,tree=plan) for w,(plan,_) in zip(x,plans) if w],
                adversary=[dict(mass=w,law={names[z]:u for z,u in p.items()},informed=b)
                           for w,(p,b) in zip(y,source) if w])


def evaluate(ds,report):
    roots={j:expand(menu) for j,menu in rights.items()}
    modes=read('reward')['procedures']
    out={}
    for d in ds:
        if not 0<=d<=1:
            raise ValueError("Specify a rational number between zero and one.")
        ps=laws(d)
        if d==0: assert len(ps)==7
        if d==1: assert len(ps)==8
        row={}
        for j,root in roots.items():
            vals=[(p,optimal(root,p)) for p in ps]
            row[j]=solve(j,d,vals,root)
            # Cross-check using the original exported record kernels.
            for rec in row[j]['adversary']:
                q=rec['law']
                assert max(oracle(list(q),j,modes,list(q.values())).values())==rec['informed']
        if report:
            print('PASS drift',d,len(ps),'vertices',*(j+' '+decimal9(row[j]['regret']) for j in roots),flush=True)
        out[str(d)]=row
    return json.dumps(out,indent=2,sort_keys=True,default=str)+'\n'


if __name__=='__main__':
    if len(sys.argv)>1:
        print(evaluate([Q(v) for v in sys.argv[1:]],False),end='')
    else:
        grid=map(Q,['0','.05','.10','.20','.30','.40','11/24','.47','85781/176112','1/2','1'])
        Path(__file__).with_suffix('.json').write_text(evaluate(grid,True))

