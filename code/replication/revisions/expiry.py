"""Finite certification stress test, including a quarterly Bellman check."""
from generate import *
def check(m,j,b,K):
    target=('R','F')[b]
    z=expires(m,j,b,K)
    best=expires(m,target,b,K)
    D=m.beta**(1+m.d)
    w=1-m.beta
    u=m.r*m.a
    f=(1-D**K)+D**K*best['net']
    suspended=(-w*m.r*m.c+D*u*(f-w*m.kappa))/(1-D+D*u)
    loss,p,h=transition(m,j,b)
    rhs=(1-D)*current(j,b)['net']-20*w*m.e*m.z*p+D*((1-h)*z['net']+h*(suspended-w*m.kappa))
    assert rhs==z['net']
    return z
def main():
    table={}
    for j,b,K in product('RF',(0,1),(1,2,4,12)):
        for m in (fixed,safe,slow_safe,replace(safe,d=1),fast):
            z=check(m,j,b,K)
        z=check(safe,j,b,K)
        h=transition(safe,('R','F')[b],b)[2]
        cycle=I/h+I/(safe.r*safe.a)+K
        table[j+str(b)+'_'+str(K)]=dict(annuity=z,cycle=cycle,off=I/(safe.r*safe.a)/cycle,moves=2/cycle)
    write('expiry',table)
    print('PASS 80 license-expiry equations')
if __name__=='__main__':main()

