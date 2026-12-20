"""Conditional group ledger, signals and losses on the original population."""
from discovery import *
def ledger(m,j,tree):
    columns=[defaultdict(F) for b in range(3)]
    def walk(node,tr):
        ends,more,prob,t,wallet,unlocked,pages,local=node
        if isinstance(tr,str):
            assert tr in ends
            for b,(p,L) in enumerate(zip(prob,columns)):
                k=D**t
                r=k*int(tr in ('R','R2'))
                f=k*int(tr=='F')
                good=(tr==files[b])
                direct=f*(F('.15') if good else F('.05'))
                harm=r*(F('.20') if good else F('.25'))
                full=F('.30')*r+F('.40')*r-harm+direct
                adoption=F('.80')*r+direct
                eligible_paid=3*full+harm
                other_paid=F('.10')*r+harm
                research=F(m.budget-wallet)/100
                total=research+r+2*f
                vals=dict(prob=1,correct=int(good),wrong=int(tr!='O' and not good),
                    alarm=int(tr in ('F','R2')),abstain=int(tr=='O'),
                    live=k,age=t,spend=research,fees=total,generated=int(unlocked),
                    targeted=int(bool(local and local[0].startswith('Q') and int(local[0][1])==b)),
                    screened=len(pages),local=int(bool(local)),
                    validated=int(bool(local and local[1][0]=='v')),
                    reached=int(bool(local and local[1]!='miss')),
                    correct_rewritten=int(tr=='R2' and b==2),
                    detected=int(tr in ('R2','F') and good),
                    false_alarm=int(b==0 and tr in ('F','R2')),
                    false_cost=2*k*int(b==0 and tr in ('F','R2')),
                    adoption=adoption,coverage=eligible_paid/3,missed=1-eligible_paid/3,
                    excluded=adoption-eligible_paid/3,persistence=1-adoption,
                    approval=F('.60')*r+direct,fail=F('.20')*r,fallback=F('.40')*r,
                    execution=F('.4')*r,assisted=direct,harm=harm,
                    eligible=20*(eligible_paid-2*adoption),other=20*(other_paid-2*adoption),
                    treasury=20*(4*adoption-eligible_paid-other_paid)-total,
                    net=k*(int(good)-int(tr!='O' and not good))-research)
                assert vals['net']==2*vals['eligible']+vals['other']+vals['treasury']
                assert vals['persistence']==1-k+k*(tr=='O')+vals['fail']+f-direct
                for key,val in vals.items(): L[key]+=p*val
            return
        a=first(tr)
        for o,(fee,child,switch,conf) in more[a].items():
            for b,L in enumerate(columns):
                L['switch']+=child[2][b]*switch
                L['disagree']+=child[2][b]*conf
            walk(child,tr[a][o])
    walk(build(m,j),tree)
    for x in columns:
        assert x['prob']==x['correct']+x['wrong']+x['abstain']==1
        assert x['missed']==x['persistence']+x['excluded']
    return [dict(x) for x in columns]

def mean(rows,pi=uniform):
    return {k:dot([r[k] for r in rows],pi) for k in rows[0]}
def assess(m,j,pi=uniform):
    a=solve(m,j,pi)
    rows=ledger(m,j,a['tree'])
    assert tuple(x['net'] for x in rows)==a['vector']
    avg=mean(rows,pi)
    assert avg['net']==a['value']
    return dict(**a,conditional=rows,average=avg)
if __name__=='__main__':
    for j in offices:
        a=assess(base,j)
        print(j,{k:round(float(v),7) for k,v in a['average'].items()})
        print('conditional',[(float(r['correct']),float(r['wrong']),float(r['false_alarm'])) for r in a['conditional']])

