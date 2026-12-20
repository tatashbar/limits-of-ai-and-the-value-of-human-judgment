"""Exact Bayes switching regions and policy boundaries for the synthetic example."""
from dataclasses import replace
from itertools import product
from fractions import Fraction as Q
from economy import initial, experiments, pilot, vote, mean, posterior
from solve import Plan,hull,edges,winner,by_action,frontier,stops,summarize

def pilots_at(d,config):
    """All root alternatives with one pilot right and two dates, pilot fee set to 0.
    Each tuple is intercept and ex ante probability of incurring the pilot charge."""
    c=replace(config,delivery=d,pilot_fee=Q(0))
    s=initial(c)
    p=Q(1,2)
    menu=by_action(c,s)
    vals={'P':(mean(winner(menu['P'],p).v,p),Q(1)), 'stop':(Q(0),Q(0))}
    for a,(cost,news) in experiments(c,s).items():
        if a=='P':continue
        for uses in product((False,True),repeat=len(news)):
            code=a+''.join('1' if x else '0' for x in uses)
            v=mean(cost,p); freq=Q(0)
            for (o,pr,sn),use in zip(news,uses):
                post=posterior(pr,p)
                group=by_action(c,sn)
                cond=max(mean(winner(ns,post).v,post) for name,ns in group.items()
                                if (name=='P')==use)
                v+=mean(pr,p)*cond
                freq+=mean(pr,p)*use
            vals[code]=(v,freq)
    return vals

def price_frontier(c):
    low=pilots_at(Q(0),c);high=pilots_at(Q(1),c)
    outside=max(v for v,f in low.values() if f==0)
    planes={}
    slopes=[]
    for key,(v,f) in low.items():
        w,f1=high[key]
        assert f==f1
        planes[key]=(v,w-v,f)
        if f:slopes.append(Plan(((v-outside)/f,(w-outside)/f),key))
    lines=hull(slopes)
    bp=edges(lines)
    segments=[dict(range=[l,h],base=k.v[0],slope=k.m,strategy=k.a)
              for k,l,h in zip(lines,bp,bp[1:])]
    for d in (Q(0),Q(1,10),Q(3,4),Q(1)):
        cut=mean(winner(lines,d).v,d)
        exact=pilots_at(d,c)
        for k,(a,b,f) in planes.items():assert exact[k]==(a+b*d,f)
        for delta in (Q(-1,10000),Q(0),Q(1,10000)):
            conf=replace(c,delivery=d,pilot_fee=cut+delta)
            v=mean(winner(frontier(conf,initial(conf)),Q(1,2)).v,Q(1,2))
            assert v==max(a+b*d-f*(cut+delta) for a,b,f in planes.values())
            assert (v>outside)==(delta<0)
    return dict(no_pilot=outside,planes=planes,segments=segments,
                base_break_even=mean(winner(lines,c.delivery).v,c.delivery))

def after_pilot(c,p=Q(1,2)):
    s=initial(c)
    fee,news=experiments(c,s)['P']
    z={}
    for name,pr,sn in news:
        post=posterior(pr,p)
        if post is None:continue
        cont=by_action(c,sn)
        values={a:mean(winner(choices,post).v,post) for a,choices in cont.items()}
        now=max(values[a] for a in 'FOR')
        vals=dict(likelihoods=pr,posterior=post,capacity=sn.k,values=values,stop=now,
                  chosen=max(values,key=values.get),conditional_gain=max(values.values())-now,
                  ex_ante_gain=mean(pr,p)*(max(values.values())-now))
        if 'W' in values:
            vals['due_posteriors']={code:posterior(prob,post) for code,prob,_ in experiments(c,sn)['W'][1]}
            vals['wait_vs_stop_clock']=now*c.clock/values['W']
        z[name]=vals
    return z

def political_grid(c):
    grid=[]
    for bias in map(Q,['-1/5','-5/28','-3/40','1/140','1/4','8/25','61/55']):
        cc=replace(c,horizon=1,bias=bias)
        v=summarize(cc)
        g,b,m,r=vote(bias)
        gain,records=experiments(cc,initial(cc))['P']
        tv=sum(abs(t[0]-t[1]) for _,t,_ in records)/2
        weighted=sum(k.k*abs(t[0]-t[1]) for _,t,k in records)/2
        assert weighted+mean(gain,Q(1,2))==v['first_actions']['P']
        grid.append(dict(bias=bias,approval=[x+y for x,y in zip(g,b)],amended=m,refused=r,
                         tv=tv,retained=weighted,field_net=mean(gain,Q(1,2)),
                         pilot_first=v['first_actions']['P'],optimal=v['bayes_value'],
                         minimax_regret=v['minimax']['regret']))
    return grid
