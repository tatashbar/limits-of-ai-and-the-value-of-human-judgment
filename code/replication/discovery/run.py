"""One customized optimal policy or minimax comparison. Prints JSON only."""
import argparse,json
from ledger import *
from regions import population,robust_game
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('--office',choices=offices,default='AH')
cli.add_argument('--budget',type=int,default=10)
cli.add_argument('--dates',type=int,default=3)
cli.add_argument('--new',type=F,default=third)
cli.add_argument('--stale',type=F,default=base.stale)
cli.add_argument('--reach',type=F,default=base.reach)
cli.add_argument('--q',type=F,default=base.high)
cli.add_argument('--screen',type=int,default=2)
cli.add_argument('--handoff',type=int,default=1)
cli.add_argument('--lag',type=int,default=1)
cli.add_argument('--waive-null',action='store_true')
cli.add_argument('--both',action='store_true')
cli.add_argument('--robust',action='store_true')
cli.add_argument('--range',nargs=2,type=F,metavar=('LOW','HIGH'))
cli.add_argument('--ordinary',nargs=2,type=F,default=(zero,F(1)),metavar=('LOW','HIGH'))
cli.add_argument('--max-new',type=F,default=F(1))
if __name__=='__main__':
    a=cli.parse_args()
    if a.both and a.robust:cli.error('The robust comparison uses voluntary charters.')
    if not all(0<=v<=1 for v in (a.new,a.stale,a.reach,a.q,a.max_new)):
        cli.error('Use fractions between 0 and 1.')
    if min(a.dates,a.budget,a.screen,a.handoff,a.lag)<0:cli.error('Resources and prices must be nonnegative.')
    m=replace(base,budget=a.budget,T=a.dates,stale=a.stale,reach=a.reach,high=a.q,
              feeS=a.screen,hand=a.handoff,lag=a.lag,waive_null=a.waive_null,forced=a.both)
    if a.robust:
        l,u=a.range or (a.stale,a.stale)
        if not (0<=l<=u<=1 and 0<=a.ordinary[0]<=a.ordinary[1]<=1):
            cli.error('Ranges must be ordered inside [0,1].')
        out=robust_game([replace(m,stale=g) for g in sorted({l,u})],population(*a.ordinary,a.max_new))
    else:
        if build(m,a.office) is None:cli.error('The required charter is infeasible.')
        out=assess(m,a.office,prior(a.new))
    print(json.dumps(out,default=str,indent=1))

