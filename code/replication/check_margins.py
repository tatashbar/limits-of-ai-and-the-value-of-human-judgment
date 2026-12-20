"""Audit-only prior band, refusal bounds and maximum error departures.
All quantities measured per pilot except the two conditional rates.
"""
from fractions import Fraction as Q
import json
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without Python optimization.")
def sign_value(p):
    return (abs(p/2-(1-p)*Q(3,8)) + abs(p/2-(1-p)*Q(5,8)))*Q('.96')-Q('.01')

def net(p):
    return sign_value(p)-abs(2*p-1)

knots=[Q(x) for x in ['0','3/7','7/16','1/2','123/224','5/9','1']]
v=[net(p) for p in knots]
# Net is affine on each subinterval (all three absolute-value zeros are listed).
assert v[0]<0 and v[1]<0 and v[2]==v[4]==0 and v[3]==Q('.11') and v[5]<0 and v[6]<0

N=Q('.259')
y=Q('.025')
true=[Q('.14'),Q('.56')]
false=[Q('.24'),Q('.06')]
ref=[N-y,y]
lo=sum(max(Q(0),n-f) for n,f in zip(ref,false))
hi=sum(min(n,t) for n,t in zip(ref,true))
assert (lo,hi)==(0,Q('.165'))

# For fixed u, intersect the eight one-dimensional constraints on v.
def feasible(u,x):
    return (max(0,u-true[0],y-false[1],max(0,Q('.8')-x)*u,
                y-min(1,Q('.2')+x)*(N-u)) <=
            min(y,u,true[1],u+false[0]-(N-y),min(1,Q('.8')+x)*u,
                y-max(0,Q('.2')-x)*(N-u)))
assert not feasible(0,0)
xmin=Q('.2')-y/N
assert xmin>0 and feasible(Q(0),xmin)
u=Q('.046')
xstar=Q('.8')-y/u
assert xstar>Q('.2') and feasible(u,xstar)
assert not feasible(u,xstar-Q(1,10**9))
out=dict(net_purchase_by_prior={str(p):g for p,g in zip(knots,v)},
         sharp_refused_good=[lo,hi],min_departure=xmin,min_departure_at_model_mass=xstar)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
print('PASS audit-only prior band and limited refusal information',xmin,xstar)

