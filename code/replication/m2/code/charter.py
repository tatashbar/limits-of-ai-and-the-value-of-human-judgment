"""Public, enforceable pilot commitment. One pilot right. See Theorem 4."""
from dataclasses import replace
from functools import lru_cache
from economy import Q, SIGNALS, mean, initial, add, mul, scale, stops, experiments, vote
from solve import Plan,hull,winner,edges,dual

def promises(intercept,slope):
    z={Q(0)}
    assert slope>0
    for world in SIGNALS:
        for g,b in world:
            p=Q(g,g+b)
            threshold=max(Q(6,5)-2*p,Q(3,4)-p)
            proposed=(threshold-intercept)/slope
            if 0<proposed<=1:z.add(proposed)
    return sorted(z)

def charter(c,intercept=Q(-1,5),slope=Q(1,4),permitted=None):
    # After P, the sponsor's binding draw applies even if amended or refused.
    zs=promises(intercept,slope) if permitted is None else sorted(permitted)
    @lru_cache(None)
    def plans(s,due=None):
        assert s.pending==(due is not None)
        local=c if due is None else replace(c,bias=intercept+slope*due)
        options={a:(Plan(v,a),) for a,v in stops(c,s).items()}
        for a,(base,news) in experiments(local,s).items():
            for z in (zs if a=='P' else [Q(0)]):
                label='P@'+str(z) if a=='P' else a
                if a=='P':
                    config=replace(c,bias=intercept+slope*z)
                    base,news=experiments(config,s)[a]
                bundle=(Plan(base,label),)
                for name,prob,sn in news:
                    children=allplans(sn,z if sn.pending else None)
                    forced=stops(c,sn)['R']
                    bundle=hull(Plan(add(l.v,mul(prob,add(scale(r.v,1-z),scale(forced,z)))),
                                     label,l.children+((name,r),))
                                 for l in bundle for r in children)
                options[label]=bundle
        return options
    @lru_cache(None)
    def allplans(s,due=None):return hull(node for group in plans(s,due).values() for node in group)
    root=initial(c)
    lines=allplans(root)
    p=Q(1,2)
    opt=winner(lines,p)
    bp=edges(lines)
    return dict(promises=zs,votes={str(z):vote(intercept+slope*z) for z in zs},
          bayes_value=mean(opt.v,p),bayes=opt.data(),minimax=dual(lines),
          pieces=[dict(interval=[x,y],**n.data()) for x,y,n in zip(bp,bp[1:],lines)],
          first_actions={k:mean(winner(ns,p).v,p) for k,ns in plans(root).items()})
