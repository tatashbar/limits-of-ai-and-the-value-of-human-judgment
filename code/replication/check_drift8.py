#!/usr/bin/env python3
"""Exact plateau proof for the three-date model. No stored results needed."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_coupled8 import Q, Z, rights, expand, optimal, fixed, decimal9

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

for office, menu in rights.items():
    model = expand(menu)
    if office == 'A':
        d = Q(11,24)
        plan = {'D':{'d+':'R','d-':'F'}}
        coef = ('-.01','0','-.12','.12')
    else:
        d = Q(85781,176112)
        use_r = {'X/0','G/0','B/0','N/1'}
        choices = {o:'R' if o in use_r else 'F' for o in model['public'][1]}
        choices['U/0'] = {'W':{'wait:'+l:'R' for l in 'gbu'}}
        plan = {'public':choices}
        coef = ('-.00455','.00945','-.624768','.176112')
    h,j,b,c = map(Q,coef)
    ret = fixed(model, plan)
    for z in Z:
        i,_,k = z
        assert ret[z] == h+j*(2*i-1)+(b+c*(2*i-1))*(2*k-1)
    assert h+(1-2*d)*c == 0 and c>j>=0 and -b>j
    balanced = max(optimal(model,{x:Q(1,2),y:Q(1,2)})
                   for x in Z if not x[2] for y in Z if y[2])
    assert 4*c+2*j < Q('1.492') and balanced < Q('.254')
    p = {z: Q(1,2)*(1-d if z[0]==z[2] else d)*(1-d if z[1]==z[2] else d) for z in Z}
    assert sum(p.values()) == 1 and optimal(model,p) == 0
    assert all(sum(p[z] for z in Z if z[2]==k and z[t]!=k) == d/2
               for k in (0,1) for t in (0,1))
    print('PASS',office,'cutoff',d,'balanced maximum',decimal9(balanced),'Bayes value',0)
