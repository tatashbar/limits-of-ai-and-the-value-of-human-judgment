"""Two fixed worlds. Generate the linked pilot, including delayed observations."""
from dataclasses import dataclass
from functools import lru_cache
from collections import defaultdict
from economy import (Q, Params, SIGNALS, LOG, political_action, mean, mul, add, pair,
                     stops, scale, posterior, comp)

@dataclass(frozen=True)
class Office:
    config:Params=Params()
    modes:tuple=('plain',)
    accuracy:Q=Q(4,5)
    fee:Q=Q(0)
    credit:Q=Q(0)
    def __post_init__(self):
        assert Q(1,2)<=self.accuracy<=1
        assert 0<=self.fee and self.config.pilot_fee+self.fee<=Q(1,4)
        assert len(set(self.modes))==len(self.modes)

@dataclass(frozen=True)
class Public:
    h:int
    b:int
    right:int
    k:Q
    due:tuple=()

def start(env):
    c=env.config
    return Public(c.horizon,c.budget,c.pilots,Q(1))

@lru_cache(None)
def gate(c,mode,r,credit=Q(0)):
    """Rows with world, official signal, Y, C, mass, posterior and vote."""
    assert mode in ('plain','private','public','binding','refusal','late','sponsor')
    out=[]
    for i,table in enumerate(SIGNALS):
        for s,(good,bad) in enumerate(table):
            for y in ([None] if mode in ('plain','sponsor') else [0,1]):
                a=Q(1) if y is None else r if y==1 else 1-r
                b=Q(1) if y is None else 1-a
                q1=good*a; q0=bad*b
                if q1+q0==0:continue
                post=(q1/(q1+q0) if mode in ('public','binding') else Q(good,good+bad))
                vote=political_action(post,1-post,c.bias+(credit if mode=='sponsor' else 0))
                if mode=='binding' and y==0:vote='N'
                for typ,p in [(1,q1/100),(0,q0/100)]:
                    if p:out.append((i,s,y,typ,p,post,vote))
    return tuple(out)


@lru_cache(None)
def process(c,mode,r,credit=Q(0)):
    # Sum over latent cells before conditioning on the current record.
    raw=defaultdict(lambda:defaultdict(lambda:[Q(0),Q(0)]))
    field=[Q(0),Q(0)]
    for i,s,y,typ,pr,post,vote in gate(c,mode,r,credit):
        show=mode in ('private','public','binding') or (mode=='refusal' and vote=='N')
        tag=('/'+str(y)) if show else ''
        def emit(x,t,prob,tail='',f=Q(1)):
            if prob:raw[(x+tag,Q(t))][(tail,Q(f))][i]+=pr*prob
        if vote=='N':
            emit('N','0.8',1,'v'+str(y) if mode=='late' else '')
        elif vote=='M':
            emit('M','0.9',1)
        else:
            d=c.delivery
            field[i]+=pr*c.scale*d*(1 if typ else -2)
            emit('X','.65',1-d)
            rel=c.reporting_good if typ else c.reporting_bad
            emit('G' if typ else 'B',1 if typ else Q(1,2),d*rel*(1-c.delay))
            emit('U','.85',d*rel*c.delay,'g' if typ else 'b',Q(20 if typ else 10,17))
            emit('U','.85',d*(1-rel),'u')
    obs=[]
    for (name,t),due in sorted(raw.items()):
        mass=tuple(sum(z[i] for z in due.values()) for i in range(2))
        tails=[]
        for (key,f),z in sorted(due.items()):
            if key:
                cond=tuple(z[i]/mass[i] if mass[i] else Q(len(tails)==0) for i in range(2))
                tails.append((key,cond,f))
        if tails:assert all(sum(z[i] for _,z,_ in tails)==1 for i in range(2))
        obs.append((name,mass,t,tuple(tails)))
    assert all(sum(z[i] for _,z,_,_ in obs)==1 for i in range(2))
    return add(tuple(field),pair(-c.pilot_fee)),tuple(obs)


def menus(env,u):
    c=env.config
    if not u.h:return {}
    actions={}
    if u.b:
        if c.allow_audit:
            x=tuple(Q(t[1][2],t[1][2]+t[0][2]) for t in LOG)
            actions['D']=(pair(-c.audit_fee),[('d+',x,1,()),('d-',comp(x),1,())])
        if c.allow_review:
            x=(1-c.review_accuracy,c.review_accuracy)
            actions['L']=(pair(-c.review_fee),[('l+',x,1,()),('l-',comp(x),1,())])
        if u.right:
            for mode in env.modes:
                g,rows=process(c,mode,env.accuracy,env.credit)
                fee=env.fee if mode!='plain' else Q(0)
                actions[mode]=(add(g,pair(-fee)),rows)
    if u.due:actions['W']=(pair(0),[('wait',pair(1),1,())])
    out={}
    for act,(g,obs) in actions.items():
        branches=[]
        for name,prob,t,due in obs:
            for tail,old,f in u.due or [('',pair(1),1)]:
                chance=mul(prob,old)
                if not any(chance):continue
                k=u.k*c.clock*(t*f if c.trust else 1)
                sn=Public(u.h-1,u.b-int(act!='W'),u.right-int(act in env.modes),k,due)
                assert 0<=k<=1 and sn.h>=0 and sn.b>=0 and sn.right>=0
                branches.append((name+(':'+tail if tail else ''),chance,sn))
        assert all(sum(z[i] for _,z,_ in branches)==1 for i in range(2))
        out[act]=(g,branches)
    return out
