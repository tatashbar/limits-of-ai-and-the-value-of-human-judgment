#!/usr/bin/env python3
"""Exact independent check of the three-date distribution result.

Reads only the fixed endpoint certificates from m3/results/comparisons.json.
Builds unconditional path coefficients from the economic primitives. Neither
the paper's program nor precomputed transition kernels are used.
"""
import json
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without Python optimization so checks remain active.")
Z = tuple(product((0,1), repeat=3))
sign = {'R':1, 'F':-1, 'O':0}
rights = {'A':('plain',), 'H':('public',), 'AH':('plain','public')}
tests = ('D','L')
D = Q(24,25)
zero = Q(0)
one = Q(1)
pilot_counts = (((33,7),(26,9),(11,14)), ((65,5),(4,4),(1,21)))


def vertices():
    """All basic feasible solutions of mass one and equal one-bit means."""
    def col(z):
        i,j,k = z
        return 1, i-k, j-k
    def determinant(a,b,c):
        return sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
    found = {}
    for keys in combinations(Z,3):
        cols = list(map(col,keys))
        d = determinant(*cols)
        if not d:
            continue
        weights = [Q(determinant(*(cols[:i]+[(1,0,0)]+cols[i+1:])),d) for i in range(3)]
        if min(weights) < 0:
            continue
        p = {z:w for z,w in zip(keys,weights) if w}
        assert sum(p.values()) == 1
        assert len({sum(w*z[t] for z,w in p.items()) for t in range(3)}) == 1
        assert all(w == Q(1,len(p)) for w in p.values())
        found['/'.join(''.join(map(str,z)) for z in p)] = p
    assert set(found) == {'000','111','001/110','010/101','011/100',
                          '001/010/100','011/101/110'}
    return found


def experiment(action, bit):
    """Atoms (record, potential late symbol, mass, factor now, factor if resolved).
    Treat an immediate U and its latent later outcome as a single joint event.
    """
    if action == 'W':
        return zero, [('wait','',one,one,one)]
    if action in tests:
        fee = Q(1,100) if action == 'D' else Q(1,20)
        s = ((Q(3,8), Q(1,2)) if action == 'D' else (Q(19,50),Q(31,50)))[bit]
        return -fee, [(action.lower()+c,'',p,one,one) for c,p in (('+',s),('-',1-s))]
    assert action in ('plain','public')
    atoms, net = [], -Q(2,25)
    def add(name, mass, factor, late='', final=None):
        atoms.append((name+suffix,late,mass,factor,factor if final is None else final))
    for g,b in pilot_counts[bit]:
        for y in ((None,) if action == 'plain' else (0,1)):
            suffix = '' if y is None else '/'+str(y)
            good = Q(g,100)*(1 if y is None else Q(1+3*y,5))
            bad = Q(b,100)*(1 if y is None else Q(4-3*y,5))
            total = good+bad
            # Unnormalized vote utilities. Ties favor approval, then amendment.
            vote = max(range(3),key=[2*good-Q(6,5)*total,good-Q(9,20)*total,0].__getitem__)
            if vote:
                add('M' if vote==1 else 'N',total,Q(9,10) if vote==1 else Q(4,5))
                continue
            add('X', total/4, Q(13,20))
            for mass, value, obs, record, factor in ((good,1,Q(4,5),'G',one),
                                                       (bad,-2,Q(2,5),'B',Q(1,2))):
                delivered = mass*Q(3,4)
                net += delivered*value/5
                add(record, delivered*obs/2, factor)
                add('U', delivered*obs/2, Q(17,20),record.lower(),factor)
                add('U', delivered*(1-obs), Q(17,20),'u')
    assert sum(t[2] for t in atoms)==1
    return net,atoms


def vector():
    return {z:zero for z in Z}


def weighted(p,v):
    return sum(m*v[z] for z,m in p.items())


def expand(menu):
    """Build all first and second action vectors once, before choosing a prior."""
    data = {(a,i):experiment(a,i) for a in tests+menu+('W',) for i in (0,1)}
    root = {}
    for a in tests+menu:
        flows = vector()
        branches = {}
        for z in Z:
            i,j,k = z
            flows[z], rows = data[a,i]
            for label,late,p,now,resolved in rows:
                at_one, choices = branches.setdefault(label,(vector(),{}))
                at_one[z] += p*D*now*(2*k-1)
                available = tests+(menu if a in tests else ())+(('W',) if late else ())
                for b in available:
                    second, leaves = choices.setdefault(b,(vector(),defaultdict(vector)))
                    reward, rows2 = data[b,j]
                    second[z] += p*reward
                    for obs,_,q,then,_ in rows2:
                        name = obs+(':'+late if late else '')
                        leaves[name][z] += p*q*D**2*resolved*then*(2*k-1)
        root[a] = flows,branches
    return root


def optimal(root,p):
    # Enumerate each possible second action by first observation. A free
    # terminal choice maximizes a signed return by taking its absolute value.
    answer = {'stop':abs(sum(w*(2*z[2]-1) for z,w in p.items()))}
    for a,(flows,branches) in root.items():
        val = weighted(p,flows)
        for at_one, choices in branches.values():
            alternatives = [abs(weighted(p,at_one))]
            for second, leaves in choices.values():
                alternatives.append(weighted(p,second)+sum(abs(weighted(p,v)) for v in leaves.values()))
            val += max(alternatives)
        answer[a] = val
    return max(answer.values())


def fixed(root,plan):
    # Apply supplied deterministic decision maps to the very same vectors.
    (a,continuation), = plan.items()
    flows, branches = root[a]
    result = flows.copy()
    for name,(at_one,choices) in branches.items():
        node = continuation[name]
        if isinstance(node,str):
            for z in Z:
                result[z] += sign[node]*at_one[z]
        else:
            (b,rules), = node.items()
            second, leaves = choices[b]
            for z in Z:
                result[z] += second[z]+sum(sign[rules[o]]*v[z] for o,v in leaves.items())
    return result


def decimal9(x):
    n = round(x*10**9)
    return ('-' if n < 0 else '')+str(abs(n)//10**9)+'.'+str(abs(n)%10**9).zfill(9)


def verify(path):
    certs = json.loads(path.read_text())['base']
    laws = vertices()
    z0,z1,z2 = Z[0], Z[-1], Z[1]
    rows = {}
    for mode in ('plain','public'):
        q0,q1 = (experiment(mode,t)[0] for t in (0,1))
        assert q0 < 0 and q1 < 1-D
        print(mode,'net pilot flows',q0,q1)
    for office,menu in rights.items():
        c = certs[office]['minimax']
        m = 1-Q(c['regret'])
        x,pi = Q(c['weight_left']), Q(c['least_favorable'])
        assert 0 < pi < 1 and 0 <= x <= 1 and m>0
        root = expand(menu)
        assert optimal(root, {z0:1-pi,z1:pi}) == m
        left,right = [fixed(root,c[side]['tree']) for side in ('left','right')]
        J = {z:x*left[z]+(1-x)*right[z] for z in Z}
        assert J[z0] == J[z1] == m and J[z2] <= -m
        rows[office] = {}
        for name,p in laws.items():
            B = optimal(root,p)
            value = weighted(p,J)
            gap = B-value
            assert 0 <= gap <= 1-m
            assert (gap==1-m) == (len(p)==1)
            rows[office][name] = (B,value,gap)
        for delta in (Q(1,100),Q(1,10),Q(1,2),Q(1)):
            p = {z1:1-delta,z2:delta}
            assert optimal(root,p)==1
            bound = 1-m*(1-delta)/(1-delta+2*pi*delta)
            assert 1-m < bound <= 1-weighted(p,J)
        print('PASS', office, 'endpoint value',m,'least favorable plus prior',pi)
    print('law  |  A (B,J,gap)  |  H (B,J,gap)  |  AH (B,J,gap)')
    for name in sorted(laws,key=lambda k:(len(k),k)):
        print(name,' | ',' | '.join(' '.join(map(decimal9,rows[a][name])) for a in rights))
    print('PASS  7 basic laws, 21 regret evaluations, 3 exact prior certificates')


if __name__ == '__main__':
    default = Path(__file__).resolve().parent/'m3'/'results'/'comparisons.json'
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else default)
