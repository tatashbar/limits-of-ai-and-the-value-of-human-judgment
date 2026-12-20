"""Recreate the exact tables and numerical proof certificates."""
import json,csv
from itertools import combinations
from pathlib import Path
from regions import *
from solve import summarize
import m3ind, m3cross
if not __debug__:raise RuntimeError("Run without -O")
out=Path(__file__).resolve().parents[1]/'results'
out.mkdir(exist_ok=True)
def save(label,x):
    (out/(label+'.json')).write_text(json.dumps(x,default=str,indent=2,sort_keys=True)+'\n')

modes=dict(A=('plain',),H=('public',),AH=('plain','public'))
half=HALF
base=value(Office())
assert base==Q('.252376112')
save('static',m3cross.check())
save('historical', [dict(economy=name,counts=table,
    R=Q(table[0][0]-2*table[1][0]-table[0][2]+table[1][2]-5,5),
    F=Q(z-10,5),positive_audit=Q(table[1][2],40)) for name,table,z in zip(('-','+'),LOG,(15,5))])
print('PASS  static control, public vs binding, multiple reversals, historical pair')

ind=m3ind.check()
lim=m3ind.bound_check()
save('independent',dict(grid=ind,endpoints=lim))
for mode in m3ind.MODES:
    for q,cert in ind[mode].items():
        e=Office(modes=(mode,),accuracy=Q(q))
        z=summarize(e)
        assert cert['value']==z['bayes_value']
        for a,key in [('P',mode),('A','D'),('H','L'),('O','O'),('R','R'),('F','F')]:
            assert cert['first'][a]==z['first_actions'][key]
print('PASS  two independent solvers, all first actions at 36 procedure and accuracy pairs')
records={}
for k,ms in list(modes.items())+[(m,(m,)) for m in ['private','binding','refusal','late']]:
    records[k]=precision(Office(modes=ms))
save('accuracy',records)
def val_at(label,q,side=0):
    data=records[label]
    if not side and str(q) in data['exact_votes']:return data['exact_votes'][str(q)]
    for row in data['pieces']:
        l,u=row['interval']
        if l<q<u or (l==q and side>=0) or (u==q and side<=0):
            return row['a']+row['b']*q
    raise AssertionError((label,q,side))
for m,label in [('public','H'),('binding','binding')]:
    for row in lim[m]:
        assert val_at(label,row['accuracy'],row['side'])==row['value']

l0=Q(42,53);u0=Q(13,16)
a0=Q(132466823,222824319); b0=Q(262642537,328610813); c0=Q(27887229,34591222)
def compare_accuracy(q):
    a,h,j=[val_at(m,q) for m in modes]
    assert (h>a)==(Q(11,20)<q<a0 or Q(11,18)<q<b0)
    assert (h==a)==(q<Q(27,53) or q==a0 or q==b0)
    assert (j>a)==(Q(11,20)<q<a0 or Q(11,18)<q<c0)
    assert (j>max(a,h))==(l0<=q<c0)
    assert j>=max(a,h)
    assert val_at('binding',q)<a
    assert val_at('private',q)>=val_at('refusal',q)>=val_at('late',q)>=a
    assert (val_at('refusal',q)>a)==(q>Q(3068485,4992433))
    assert (val_at('late',q)>a)==(q>Q(385,563))
cuts={v for data in records.values() for row in data['pieces'] for v in row['interval']}
cuts.update([a0,b0,c0,l0,Q(27,53),Q(11,20),Q(11,18),Q(3068485,4992433),Q(385,563)])
# Include every intersection of two affine pieces, even an isolated tie.
# No comparison changes sign inside the resulting open intervals. At a
# voting discontinuity compare the actual tie rule, never a one-sided value.
refined=set(cuts)
for x,y in zip(sorted(cuts),sorted(cuts)[1:]):
    for i,j in combinations(records,2):
        left=val_at(i,x,1)-val_at(j,x,1)
        right=val_at(i,y,-1)-val_at(j,y,-1)
        if left*right<0:
            refined.add(x+(y-x)*left/(left-right))
for q in sorted(refined):compare_accuracy(q)
for x,y in zip(sorted(refined),sorted(refined)[1:]):
    compare_accuracy((x+y)/2)
print('PASS  voting-cell limits, strict synergy, refusal-only and late evidence cutoffs')


# Every pure contingent plan gives an affine function of (r,fee) within
# this voting cell. Enumerate polygon vertices to bound ALL the other plans.
def vector(a,b,d):return (Q(a),Q(b),Q(d))
A=vector(base,0,0)
P=vector('.4624901416','-.2628886504',-1)
J=vector('.3862348112','-.1660378656','-.5')
L=vector('.3509891184','-.1660378656','-.5')
L0=vector('.1804',0,0)
def evaluate(u,x,y):return u[0]+u[1]*x+u[2]*y
def check_planes(which,planes):
    lns=[vector(-l0,1,0),vector(-u0,1,0),vector(0,0,1),vector('-.17',0,1)]
    lns.extend(tuple(x-y for x,y in zip(a,b)) for a,b in combinations(planes,2))
    points=set()
    for (a,b,d),(i,j,k) in combinations(lns,2):
        z=b*k-j*d
        if not z:continue
        r=(i*d-a*k)/z; fee=(a*j-i*b)/z
        if l0<=r<=u0 and 0<=fee<=Q('.17'):points.add((r,fee))
    answer=[]
    for r,fee in sorted(points):
        e=Office(modes=modes[which],accuracy=r,fee=fee)
        value0=value(e)
        assert value0==max(evaluate(t,r,fee) for t in planes),(which,r,fee,value0)
        answer.append(dict(accuracy=r,fee=fee,value=value0))
    return dict(planes=planes,checks=answer)
wedge={'H':check_planes('H',[P,L,L0]),'AH':check_planes('AH',[A,J])}
assert evaluate(P,b0,0)==base and evaluate(J,c0,0)==base
for x in (l0,u0):
    assert evaluate(J,x,0)>evaluate(P,x,0)
    assert evaluate(L,x,0)<base
wedge['fee_at_four_fifths']=2*(evaluate(J,Q('.8'),0)-base)
assert wedge['fee_at_four_fifths']==Q('.00205681344')
wedge['fee_segments']={label:by_fee(Office(modes=names)) for label,names in modes.items()}
wedge['after_diagnostic']={}
e=Office(modes=modes['AH'])
for k,pr,sn in menus(e,start(e))['L'][1]:
    p=posterior(pr,HALF)
    wedge['after_diagnostic'][k]={a:mean(winner(rows,p).v,p) for a,rows in by_action(e,sn).items()}
save('fee_region',wedge)
print('PASS  exact two-parameter fee-region polygon certificates')

e=Office(modes=SET,credit=Q(2))
z=summarize(e)
stats={}
for m in SET:
    t=metrics(e,m)
    t['field']=process(e.config,m,e.accuracy,e.credit)[0]
    t['welfare']=z['first_actions'][m]
    t['continuation']=t['welfare']-mean(t['field'],half)
    t['rows']=gate(e.config,m,e.accuracy,e.credit)
    t['kernel']=process(e.config,m,e.accuracy,e.credit)[1]
    stats[m]=t
def corrected(m):
    t=stats[m]
    return (mean(t['review1_refusal'],half)-Q('.2')*mean(t['refused'],half))/Q('.6')
assert corrected('private')==Q('.06')
assert corrected('public')==-Q(67,1500)
assert stats['sponsor']['tv']==0
training={}
for metric,choice in zip(MEASURES,['binding','sponsor','public']):
    pieces0=proxy_frontier(e,metric)
    assert pieces0[-1]['first']==choice
    assert pieces0[0]['end_values'][0]==z['bayes_value']
    assert pieces0[-1]['end_values']==(stats[choice]['welfare'],mean(stats[choice][metric],half))
    for m,t in stats.items():
        for i in (0,1):assert stats[choice][metric][i]>=t[metric][i]
    training[metric]=dict(lines=pieces0,best=choice,loss=z['bayes_value']-stats[choice]['welfare'])
save('reward',dict(procedures=stats,blends=training,full_menu=z,private_inversion=corrected('private'),
                   invalid_public_inversion=corrected('public')))
print('PASS  proxy reward switches, conservative losses, refusal selection and inversion')


settings={'base':{},'one_date':dict(horizon=1),'one_voucher':dict(budget=1),
 'no_archive':dict(allow_audit=False),'no_diagnostic':dict(allow_review=False),
 'uninformative':dict(review_accuracy=half),'perfect_diagnostic':dict(review_accuracy=Q(1)),
 'free_perfect':dict(review_accuracy=Q(1),clock=Q(1),review_fee=Q(0)),
 'pilot_banned':dict(pilots=0),'no_execution':dict(delivery=Q(0)),
 'full_execution':dict(delivery=Q(1)),'automatic':dict(bias=Q(2),delivery=Q(1)),
 'immediate':dict(delay=Q(0)),'late':dict(delay=Q(1)),
 'no_receipts':dict(reporting_good=Q(0),reporting_bad=Q(0)),
 'no_trust':dict(trust=False),'short_window':dict(clock=Q('.8')),
 'file_toll':dict(toll=half),'high_toll':dict(toll=Q(1)),
 'archive_only':dict(pilots=0,allow_review=False),
 'no_learning':dict(pilots=0,review_accuracy=half,allow_audit=False)}
for xi in [Q(0),HALF,Q(1)]:
    t=Q('.62')
    settings['common_'+str(xi)]=dict(review_accuracy=t+(1-xi)*t*(1-t)*(2*t-1))
variants={}
with (out/'sensitivity.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['case','A','H','AH','vs_A','vs_best','joint_first','regret_A','regret_H','regret_AH'])
    for key,args in settings.items():
        items={k:summarize(Office(config=Params(**args),modes=ms)) for k,ms in modes.items()}
        a,h,j=[d['bayes_value'] for d in items.values()]
        regrets=[d['minimax']['regret'] for d in items.values()]
        assert j>=max(a,h)
        decision=items['AH']['bayes']['tree']
        fmt=lambda x:f'{float(x):.11f}'
        w.writerow([key,*map(fmt,[a,h,j,j-a,j-max(a,h)]),next(iter(decision)) if isinstance(decision,dict) else decision,*map(fmt,regrets)])
        variants[key]=dict(overrides=args,A=items['A'],H=items['H'],AH=items['AH'])
assert variants['base']['AH']['bayes_value']==Q('.25340451872')
assert variants['archive_only']['AH']['bayes_value']==Q('.116375')
assert variants['automatic']['AH']['bayes_value']==Q('.1804')
assert variants['no_learning']['AH']['minimax']['regret']==1
assert variants['free_perfect']['AH']['minimax']['regret']==0
save('comparisons',variants)
save('additional', {m:summarize(Office(modes=(m,))) for m in ('private','binding','refusal','late')})
print('PASS ',len(variants),'scenarios across all three institutions and both criteria')

# Diagram source from the exact cells. Each jump gets its left and right limits.
def diagram(label,color):
    data=records[label]
    tex=[]
    def point(x,y):
        return f"({float((x-half)*2):.9f},{float((y-Q('.16'))/Q('.24')):.9f})"
    for s in data['pieces']:
        x,y=s['interval'];u,v=s['limits']
        assert s['a']+s['b']*x==u and s['a']+s['b']*y==v
        tex.append(r'\draw['+color+r',line width=1pt] '+point(x,u)+' -- '+point(y,v)+';')
        for p,z in [(x,u),(y,v)]:
            if str(p) in data['exact_votes'] and z!=data['exact_votes'][str(p)]:
                tex.append(r'\draw['+color+',fill=white] '+point(p,z)+' circle[radius=1.15pt];')
    for q,v in data['exact_votes'].items():
        tex.append(r'\fill['+color+'] '+point(Q(q),v)+' circle[radius=1.15pt];')
    return '\n'.join(tex)
(out.parents[2]/'figures'/'curves.tex').write_text(diagram('private','teal')+'\n'+diagram('H','rust')+'\n')


# Independent direct calculation of each proxy optimum and first challenger.
# After a pilot only true welfare can change. For an earlier diagnostic
# explicitly enumerate both continuations using scalar maximization.
def check_reward(metric):
    from itertools import product
    options=by_action(e,start(e))
    def after(u,p,age):
        acts=by_action(e,u)
        for label,ls in acts.items():
            true=mean(winner(ls,p).v,p)
            proxy=e.config.clock**age*mean(stats[label][metric],p) if label in SET else Q(0)
            yield label,true,proxy
    pts=[]
    for a,t,s in after(start(e),HALF,0):
        if a not in ('D','L'):pts.append((a,t,s))
    for a,(flow,news) in menus(e,start(e)).items():
        if a not in ('D','L'):continue
        ((nm,x,u),(nm2,y,v))=news
        for i,j in product(after(u,posterior(x,HALF),1),after(v,posterior(y,HALF),1)):
            left=mean(x,HALF);right=1-left
            t=mean(flow,HALF)+left*i[1]+right*j[1]
            s=left*i[2]+right*j[2]
            pts.append((a+'/'+i[0]+'/'+j[0],t,s))
    best=max((w,s) for _,w,s in pts)
    rows=training[metric]['lines']
    assert best==rows[0]['end_values']
    assert max((s,w) for _,w,s in pts)==rows[-1]['end_values'][::-1]
    limits=[((best[0]-w)/(best[0]-w+s-best[1]),name) for name,w,s in pts if s>best[1]]
    assert min(limits)==(rows[0]['interval'][1],'L/private/public')
    for row in rows:
        for x in row['interval']:
            assert max((1-x)*w+x*s for _,w,s in pts)==mean(row['end_values'],x)
    return pts
save('reward_enumeration',{metric:check_reward(metric) for metric in MEASURES})

# Separate numerical controls for allowing a rewrite, a loss of access,
# and an assessor paid for a positive report.
assert Q('.96')*Q('.24')/2-Q('.05')==Q('.0652')
def report(y,bonus,penalty):
    return max((0,1),key=lambda z:(bonus*z-penalty*(z!=y),z==y))
assert [[report(y,b,1) for y in (0,1)] for b in (0,1,2)]==[[0,1],[0,1],[1,1]]
assert all(Q(x)-Q('.30')<0 for x in ('-.05','.05'))
print('PASS  direct enumeration of proxy competitors and the first divergence threshold')

