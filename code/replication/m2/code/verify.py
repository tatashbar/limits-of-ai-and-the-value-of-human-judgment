"""Offline replication entry. Run with Python 3.10 or later without -O."""
from pathlib import Path
from fractions import Fraction as Q
from dataclasses import replace,asdict
import csv,json
from economy import Params,initial,LOG,mean,pilot,experiments,add,scale,posterior
from solve import summarize,frontier,winner
from boundaries import political_grid,price_frontier,after_pilot
from charter import charter
import independent, charter_check, ties

if not __debug__:raise RuntimeError('Use Python without -O so checks are executed.')
out=Path(__file__).resolve().parents[1]/'results'
out.mkdir(exist_ok=True)
def save(name,data):
    (out/(name+'.json')).write_text(json.dumps(data,indent=2,default=str,sort_keys=True)+'\n')
def label(tree):
    return tree if isinstance(tree,str) else next(iter(tree))

def test_legacy():
    p,d,c=Q(1,2),Q(4,5),Q(7,100)
    r=1-p
    pay=[];prev=None
    for k in range(11):
        v=sum(r**j*(p*d**(j+1)-c) for j in range(k))+(r*d)**k/2
        if k:assert v-prev==r**(k-1)*(d**(k-1)*(d*(1+p)-1)/2-c)
        prev=v
        pay.append(dict(k=k,V=v,accuracy=1-r**k/2,regret_unit_gap_if_free=r**k/2))
    assert [z['V'] for z in pay[:4]]==list(map(Q,['.5','.53','.535','.5335']))
    assert max(pay,key=lambda z:z['V'])['k']==2
    for p in [Q(0),Q(1,4),Q(1,2),Q(1)]:
        for n in range(6):
            null=1-sum((1-p)**j*p for j in range(n))
            assert null/2==(1-p)**n/2
    return pay

def ledger():
    data=[]
    for i,t in enumerate(LOG):
        (g,e,r),(b,f,l)=t
        assert g+b==40 and g+e+b+f==60 and g+e+r==70 and b+f+l==30
        assert Q(g+e,60)>=Q(3,4) and Q(r,40)<=Q(13,20)
        R=Q(g-2*b-r+l-5,5)
        yes=[15,5][i]
        assert Q(30-yes,100-yes)<Q(7,10)
        F=Q(yes-10,5)
        assert R==(-1,1)[i] and F==-R
        def choose(x,y):return max(x-2*y,y-x,0)
        pr=Q(choose(g,b)+choose(e,f)+choose(r,l)-5,5)
        pf=Q(choose(0,yes)+choose(70,30-yes)-10,5)
        assert (pr,pf)==[(2,9),(5,3)][i]
        data.append(dict(table=t,R=R,F=F,planner_R=pr,planner_F=pf,
                         approved_posterior=Q(g+e,60),refusal_posterior=Q(r,40)))
    paths=[]
    for code,P,N in [('R1',3,0),('R0',0,1),('F1',1,1),('F0',3,0)]:
        dP,dN,net=P-2,N-2,4-P-N
        paths.append(dict(path=code,paid=(P,N),exclusion=Q(3-P,3),incidence=(dP,dN,net),W=2*dP+dN+net))
    assert [z['W'] for z in paths]==[1,-2,-1,1]
    return dict(worlds=data,paths=paths)

def compare(z,iv):
    assert len(z['pieces'])==len(iv)
    for n,j in zip(z['pieces'],iv):
        assert n['payoffs']==j['payoff'] and tuple(n['interval'])==tuple(j['prior'])

save('controls',test_legacy());save('ledger',ledger())
c=Params()
base=summarize(c)
direct=independent.verify()
assert base['bayes_value']==direct['bayes_half']['value']
assert base['minimax']['regret']==direct['minimax']['dual_lower_bound']
assert base['minimax']['least_favorable']==direct['minimax']['prior_plus']
assert base['minimax']['weight_left']==direct['minimax']['probability_left']
compare(base,direct['open_intervals'])
save('base',base);save('independent',direct)
save('kernel',dict(config=asdict(c),pilot=pilot(c),paths=after_pilot(c)))
assert after_pilot(c)['U']['wait_vs_stop_clock']==Q(748,871)
assert after_pilot(c)['U']['conditional_gain']==Q(232,9375)
print('PASS  identification bridge, planner, two controls, ten policy pieces and minimax equality')

price=price_frontier(c)
assert price['base_break_even']==Q('.151976112')
assert price['segments'][1]['range'][0]==Q(2233815,2772208)
# Each eliminated plane is dominated on the positive fee half-strip by a
# retained plane, or by H00 whenever it can overtake H10.
planes=price['planes']
for a,dom in [('stop','H00'),('A00','H00'),('H01','H10'),('A01','H10'),
              ('A11','P'),('H11','P')]:
    u,v,w=planes[a];x,y,z=planes[dom]
    assert u<=x and u+v<=x+y and w>=z
# A10 lies below a convex combination of H00 and H10 with matching usage.
for d in (0,1):
    def val(t):return planes[t][0]+planes[t][1]*d
    assert val('A10')<Q(7,8)*val('H10')+Q(1,8)*val('H00')
assert planes['A10'][2]==Q(7,8)*planes['H10'][2]
save('fee_boundary',price)
pol=political_grid(c);save('vote_grid',pol)
assert pol[-1]['tv']==0 and pol[2]['tv']==Q('.303')
assert pol[2]['pilot_first']==Q('.227716') and pol[-1]['pilot_first']==Q('-.065')
print('PASS  nine test plans plus stop, exact fee boundary, seven vote regions')

ch=charter(c)
ext=charter(c,permitted=[Q(0),Q(1)])
ref=charter_check.check()
for x,key in [(ch,'all_charters'),(ext,'public_endpoints')]:
    b=ref[key];d=x['minimax']
    compare(x,b['open_intervals'])
    assert x['bayes_value']==b['bayes_value'] and d['regret']==b['lower_bound']
    assert d['least_favorable']==b['least_favorable_plus']
    assert d['weight_left']==b['probability_left']
    assert d['achieved']==b['payoff']
assert ch['promises']==[Q(0),Q(3,35),Q(1,2),Q(29,35)]
assert ch['bayes_value']==Q('.5153449184')
assert ext['bayes_value']==Q('.1804')
# Fixed response region beginning at 3/35. Forced vs discretionary values.
bias=Q(-5,28)
free=summarize(replace(c,bias=bias))['first_actions']['P']
locked=charter(c,intercept=bias-Q(1,4),permitted=[Q(1)])['first_actions']['P@1']
assert locked-free==Q('-.627238192')
assert free+(locked-free)*Q(3,35)==ch['bayes_value']
pending=pilot(replace(c,bias=bias))[2]
restored=c.clock*Q(17,20)*sum(prob[1]*f for prob,f in pending.values())
assert restored==Q(4812,5375)
save('charter',dict(full=ch,public_endpoints=ext,free=free,locked=locked,
                    expected_restored=restored))
save('charter_independent',ref)
save('ties',ties.check())
print('PASS  charter thresholds, both envelopes, discretionary and forced branches')

changes={
 'base':{},'no_tests':dict(horizon=0),'one_date':dict(horizon=1),
 'one_coupon':dict(budget=1),'three_dates':dict(horizon=3,budget=3),
 'pilot_closed':dict(pilots=0),'audit_only':dict(allow_review=False,pilots=0),
 'no_audit':dict(allow_audit=False),'no_review':dict(allow_review=False),
 'no_reports':dict(reporting_good=Q(0),reporting_bad=Q(0)),
 'no_trust_effect':dict(trust=False),'automatic_pilot':dict(bias=Q(2)),
 'short_window':dict(clock=Q(4,5)),'no_decay':dict(clock=Q(1)),
 'uninformative_review':dict(review_accuracy=Q(1,2)),
 'perfect_private_review':dict(review_accuracy=Q(1)),
 'perfect_free_review':dict(review_accuracy=Q(1),review_fee=Q(0),clock=Q(1)),
 'abstain':dict(toll=Q(1,2)),'conditional_pilot':dict(delivery=Q(1),pilot_fee=Q('.185')),
 'audit_first':dict(review_fee=Q('.18'),pilot_fee=Q('.23')),
 'no_learning':dict(pilots=0,allow_audit=False,review_accuracy=Q(1,2)),
 'unequal_benchmarks':dict(toll=Q(1))}
for par,values in [('delivery',['0','.25','.50','1']),('delay',['0','.25','.75','1']),
                   ('pilot_fee',['0','.03','.10','.13','.20'])]:
    for v in values:changes[par+'_'+v]={par:Q(v)}
variants={}
with (out/'sensitivity.csv').open('w',newline='') as stream:
    w=csv.writer(stream,lineterminator='\n')
    w.writerow(['case','Bayes_first','Bayes_value','B_minus','B_plus','prior_plus','minimax_regret',
                'first_left','weight_left','first_right'])
    for key,mods in changes.items():
        conf=replace(c,**mods)
        z=summarize(conf);d=z['minimax']
        variants[key]={'overrides':mods,'solution':z}
        w.writerow([key,label(z['bayes']['tree'])]+[format(float(x),'.10f') for x in
            [z['bayes_value'],*d['informed'],d['least_favorable'],d['regret']]]+
            [label(d['left']['tree']),format(float(d['weight_left']),'.10f'),label(d['right']['tree'])])
save('variants',variants)
assert variants['perfect_free_review']['solution']['minimax']['regret']==0
assert variants['no_learning']['solution']['minimax']['regret']==1
assert variants['uninformative_review']['solution']['bayes_value']==variants['no_review']['solution']['bayes_value']
assert variants['audit_first']['solution']['bayes_value']==Q('.116375')
assert variants['abstain']['solution']['bayes_value']==0
print('PASS ',len(variants),'settings, including costs, delay, coverage, abstention and unequal benchmarks')

# The release date changes real capacity. A delay can be beneficial.
def counterexample(delay):
    conf=replace(c,delay=Q(delay),reporting_good=Q(0),horizon=1)
    p=Q(3,5)
    opt=winner(frontier(conf,initial(conf)),p)
    assert opt.a=='P' and all(r.a==('F' if key=='M' else 'R') for key,r in opt.children)
    return {'plan':opt.data(),'value':mean(opt.v,p)}
u,v=counterexample(0),counterexample(1)
assert v['value']==Q('.284644') and v['value']-u['value']==Q('.0002016')
save('delay_reversal',dict(immediate=u,all_late=v,prior=Q(3,5)))
print("PASS  reversed ties and public reporting delay")

# Majority diagnostic for one remaining test date. All three data streams
# agree by construction on a common-draw event, independent otherwise.
r=c.review_accuracy
a=r*(1-r)*(2*r-1)
gain=2*c.clock*a
cut=1-(Q('.227716')-Q('.1804'))/gain
assert cut==Q(127601,226176)
record={}
for shared in (Q(0),cut,Q(1)):
    accuracy=r+(1-shared)*a
    vv=summarize(replace(c,horizon=1,review_accuracy=accuracy))
    vals=vv['first_actions']
    assert vals['H']==Q('.1804')+gain*(1-shared)
    assert vals['P']==Q('.227716')
    assert vv['bayes_value']==max(vals['H'],vals['P'])
    record[str(shared)]={'accuracy':accuracy,'first_actions':vals}
save('common_error',dict(cutoff=cut,rows=record))
print('PASS  common review errors and exact pilot switch')
