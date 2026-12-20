"""Minimax procurement of a single binary archive report with private randomization."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from drift import game

def setup():
    saved=json.loads((here.parent/'revisions'/'results'/'audit.json').read_text())
    lines=[tuple(map(F,r[2])) for r in saved['pieces']]
    ids=list(combinations_with_replacement(range(len(lines)),2))
    x={F(0),F(1)}
    crosses={}
    for i,j in ids:
        if i==j:continue
        a,b=lines[i]
        c,d=lines[j]
        assert a-b<c-d
        t=(d-b)/(a-b-c+d)
        assert 0<t<1
        x.add(t)
        crosses[i,j]=t
    pts=sorted(x)
    payouts=[[a*t+b*(1-t) for t in pts] for a,b in lines]
    top=list(map(max,zip(*payouts)))
    losses=[[v-max(p,q) for v,p,q in zip(top,payouts[i],payouts[j])] for i,j in ids]
    return ids,pts,crosses,losses,top,lines
ids,pts,crosses,losses,top,lines=setup()
def run(fee):
    fee=F(fee)
    assert fee>=0
    M=[[3+fee-(v+fee*(i!=j)) for v in vs] for (i,j),vs in zip(ids,losses)]
    x,y,v=game(M)
    chosen=[(i+1,j+1,w,crosses.get((i,j))) for (i,j),w in zip(ids,x) if w]
    adverse=[(t,w) for t,w in zip(pts,y) if w]
    return dict(regret=3+fee-v,purchase=sum((w for i,j,w,_ in chosen if i!=j),F(0)),
                strategies=chosen,adverse=adverse)

from functools import lru_cache
run=lru_cache(None)(run)

def certificate():
    stop=1-min(top)
    def piece(a,b):
        A=run(a);B=run(b)
        va,pa=A['regret'],A['purchase']
        vb,pb=B['regret'],B['purchase']
        assert pa>=pb
        if va+(b-a)*pa==vb:return [(a,b,pa,va-a*pa,A['strategies'])]
        if vb-(b-a)*pb==va:return [(a,b,pb,vb-b*pb,B['strategies'])]
        t=(vb-b*pb-va+a*pa)/(pa-pb)
        assert a<t<b
        if run(t)['regret']==va+(t-a)*pa:
            return [(a,t,pa,va-a*pa,A['strategies']),(t,b,pb,vb-b*pb,B['strategies'])]
        return piece(a,t)+piece(t,b)
    segs=[]
    for l,r,p,y,s in piece(F(0),F(1)):
        if segs and segs[-1][2]==p:
            assert segs[-1][3]==y
            segs[-1][1]=r
        else:segs.append([l,r,p,y,s])
    assert segs[-1][0]==stop and segs[-1][2]==0 and segs[-1][3]==stop
    witnesses=[(k,run(k)) for k in sorted(set([s[0] for s in segs]+[F(1),F(1,5)]))]
    return dict(lines=lines,points=pts,rows=len(ids),threshold=stop,segments=segs,certificates=witnesses)

if __name__=='__main__':
    out=here/'results'
    out.mkdir(exist_ok=True)
    obj=certificate()
    (out/'private_audit.json').write_text(json.dumps(obj,indent=1,default=str)+'\n')
    print('Rows, laws',len(ids),len(pts))
    for l,r,p,y,s in obj['segments']:
        print('fee',float(l),float(r),'prob',float(p),'loss at zero',float(y))
    print('PASS all price regions with private report design')

