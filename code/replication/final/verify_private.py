"""Read private-audit certificates and verify all inequalities without solving an LP."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations
import json,sys
here=Path(__file__).resolve().parent
root=here.parent/'revisions'
sys.path.insert(0,str(root))
from plans import account,bayes,policies
if not __debug__:raise RuntimeError('Keep assertions enabled.')
cert=json.loads((here/'results/private_audit.json').read_text())
raw=json.loads((root/'results/audit.json').read_text())['pieces']
pair={i:tuple(map(Q,x)) for i,x in enumerate(cert['lines'],1)}
front=set()
groups={}
price=Q(1,5)
for i,(l,r,v,tree) in enumerate(raw,1):
    assert tuple(map(Q,v))==pair[i]
    gs=account('AH',tree,tuple(policies),premium=price)
    groups[i]=gs
    assert tuple(x['net'] for x in gs)==pair[i]
    for t in [Q(l),Q(r)]:
        assert bayes('AH',tuple(policies),t,premium=price)['value']==t*pair[i][0]+(1-t)*pair[i][1]
        front.add(t)
def value(i,t):return t*pair[i][0]+(1-t)*pair[i][1]
def best(t):return max(value(i,t) for i in pair)
rows=[(i,i) for i in pair]+list(combinations(pair,2))
cross={(i,j):(pair[i][1]-pair[j][1])/(pair[i][1]-pair[j][1]+pair[j][0]-pair[i][0]) for i,j in combinations(pair,2)}
laws=set(cross.values())|{Q(0),Q(1)}
assert laws==set(map(Q,cert['points'])) and front<=laws
assert len(rows)==55 and len(laws)==47
assert 1-min(map(best,laws))==Q(cert['threshold'])
loss={(i,j,t):best(t)-max(value(i,t),value(j,t)) for i,j in rows for t in laws}
def verify(weights,fee,R):
    assert sum(Q(w) for i,j,w,x in weights)==1
    for i,j,w,x in weights:
        assert Q(w)>0 and (i,j) in rows and (x is None if i==j else Q(x)==cross[i,j])
    assert max(sum(Q(w)*(loss[i,j,t]+(i!=j)*fee) for i,j,w,x in weights) for t in laws)==R
def main():
    checked={}
    for k,z in cert['certificates']:
        k=Q(k)
        R=Q(z['regret'])
        verify(z['strategies'],k,R)
        mu=[(Q(t),Q(w)) for t,w in z['adverse']]
        assert sum(w for t,w in mu)==1 and min(w for t,w in mu)>0
        assert min(sum(w*loss[i,j,t] for t,w in mu)+(i!=j)*k for i,j in rows)==R
        checked[k]=R
    last=Q(0)
    for a,b,p,y,s in cert['segments']:
        a,b,p,y=map(Q,(a,b,p,y))
        assert a==last<b and p==sum(Q(w) for i,j,w,x in s if i!=j)
        for k in (a,b):
            verify(s,k,p*k+y)
            assert checked[k]==p*k+y
        last=b
    assert last==1 and not p
    print('PASS endpoint certificates for all 12 ranges, 55 policy rows and 47 adverse frequencies')
if __name__=='__main__':main()

