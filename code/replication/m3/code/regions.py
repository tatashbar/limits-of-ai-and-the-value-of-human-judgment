"""Exact affine envelopes in accuracy, extra fee or proxy weight.
Compute each contribution at two interior points of an open voting cell.
Unnormalized path mass cancels any conditional-likelihood denominator.
"""
from dataclasses import replace
from institutions import *
from solve import Plan, hull, edges, winner, by_action, frontier
HALF=Q(1,2)
SET=('plain','private','public','binding','sponsor')
MEASURES=('rating','approval','recorded')

def cutpoints(modes):
    cuts={HALF,Q(1)}
    if set(modes).intersection({'binding','public'}):
        for tab in SIGNALS:
            for g,b in tab:
                for z in [Q(9,20),Q(3,4)]:
                    x=z*b/(z*b+(1-z)*g)
                    if x>=HALF:cuts.add(x)
                    if x<HALF and 'public' in modes:cuts.add(1-x)
    return sorted(cuts)

def metrics(env,mode):
    """Rating = agreement between Y and approving the pilot. Approval is pre-delivery.
    Recorded reward is immediate G minus twice B, with all other records scored zero."""
    c=env.config; r=env.accuracy
    stats=defaultdict(lambda:[Q(0),Q(0)])
    for i,s,y,typ,pr,post,vote in gate(c,mode,r,env.credit):
        ap=vote=='A'
        match=Q(int((y==1)==ap)) if y!=None else r if bool(typ)==ap else 1-r
        stats['rating'][i]+=pr*match
        stats['approval'][i]+=pr*ap
        stats['refused'][i]+=pr*(vote=='N')
        stats['refused_C1'][i]+=pr*(vote=='N')*typ
        stats['labelled_refusal'][i]+=pr*(vote=='N')*(mode in ('private','public','binding','refusal'))
        stats['delivered'][i]+=pr*ap*c.delivery
        stats['good_delivered'][i]+=pr*ap*c.delivery*typ
        stats['review1_refusal'][i]+=pr*(vote=='N')*(y==1)
        stats['recorded'][i]+=pr*ap*c.delivery*(1-c.delay)*(c.reporting_good if typ else -2*c.reporting_bad)
    _,rows=process(c,mode,r,env.credit)
    for key,z,_,_ in rows:
        for i in [0,1]:
            stats[key[0]][i]+=z[i]
    stats['tv']=sum(abs(z[1]-z[0]) for _,z,_,_ in rows)/2
    assert stats['recorded']==[g-2*b for g,b in zip(stats['G'],stats['B'])]
    return dict(stats)

def build(env,lo,hi,axis='accuracy',prior=HALF):
    """Each line is a plan's value at the two limits of the parameter cell.
    In a proxy run lines contain (true welfare, training score)."""
    proxy=axis in MEASURES
    if proxy:
        assert lo==0 and hi==1
        pair_env=(env,env)
        metric={m:metrics(env,m)[axis] for m in env.modes}
    else:
        assert axis in ('accuracy','fee')
        pair_env=tuple(replace(env,**{axis:q}) for q in ((2*lo+hi)/3,(lo+2*hi)/3))
    cfg=env.config
    def evaluate(masses,flows,ag,age):
        a,b=[sum(m*v for m,v in zip(t,f)) for t,f in zip(masses,flows)]
        if not proxy:return (2*a-b,2*b-a)
        score=sum(m*v for m,v in zip(masses[0],metric[ag])) if ag in metric else Q(0)
        return (a,score*cfg.clock**age)
    def tree(states,masses):
        h=states[0].h
        assert h==states[1].h
        opts={}
        for a in ('R','F','O'):
            flows=[stops(cfg,u)[a] for u in states]
            opts[a]=(Plan(evaluate(masses,flows,a,cfg.horizon-h),a),)
        menu=[menus(e,s) for e,s in zip(pair_env,states)]
        assert list(menu[0])==list(menu[1])
        for a,(flow,b0) in menu[0].items():
            f1,b1=menu[1][a]
            assert len(b0)==len(b1)
            partial=(Plan(evaluate(masses,(flow,f1),a,cfg.horizon-h),a),)
            for (k,x,u),(l,y,v) in zip(b0,b1):
                assert k==l
                nxt=(mul(masses[0],x),mul(masses[1],y))
                sub=tree((u,v),nxt)
                lines=hull(q for group in sub.values() for q in group)
                partial=hull(Plan(add(old.v,new.v),a,old.children+((k,new),)) for old in partial for new in lines)
            opts[a]=partial
        return opts
    opts=tree(tuple(start(e) for e in pair_env),((1-prior,prior),)*2)
    return hull(n for g in opts.values() for n in g),opts


def pieces(lines,lo,hi):
    points=[lo+(hi-lo)*x for x in edges(lines)]
    return [dict(interval=[x,y],a=n.v[0]-lo*n.m/(hi-lo),b=n.m/(hi-lo),
                 first=n.a,tree=n.tree(),cell=[lo,hi],end_values=n.v,limits=[mean(n.v,(q-lo)/(hi-lo)) for q in (x,y)]) for x,y,n in zip(points,points[1:],lines)]

def value(e,p=HALF):
    model=frontier(e,start(e))
    return mean(winner(model,p).v,p)

def precision(env,prior=HALF):
    cuts=cutpoints(env.modes)
    rows=[]
    for lo,hi in zip(cuts,cuts[1:]):
        seg=pieces(build(env,lo,hi,prior=prior)[0],lo,hi)
        for s in seg:
            q=sum(s['interval'])/2
            assert value(replace(env,accuracy=q),prior)==s['a']+s['b']*q
        rows.extend(seg)
    return dict(pieces=rows,exact_votes={str(q):value(replace(env,accuracy=q),prior) for q in cuts})

def by_fee(env):
    high=Q(1,4)-env.config.pilot_fee
    lines,_=build(env,Q(0),high,axis='fee')
    return pieces(lines,Q(0),high)

def proxy_frontier(env,metric):
    lines,_=build(env,Q(0),Q(1),axis=metric)
    return pieces(lines,Q(0),Q(1))

