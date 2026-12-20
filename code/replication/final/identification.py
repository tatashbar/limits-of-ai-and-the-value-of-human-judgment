"""Standalone checks for §§2–4, Appendix A and the public bit in Appendix C.
Run with ordinary Python 3, no third-party packages. All decisions use rationals.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb


def grid(n=4):
    """Integer six-cell populations, enumerating matches of true/flagged approvals."""
    count = ok = 0
    for u in range(0, n+1, 2):
        b = n-u
        for ta, tf in product(range(u//2, u+1), range(b//2+1)):
            # The political tie goes to the recommendation. ta,tf are mass limits.
            laws = []
            for X,Y,Z,r in product(range(u+1),range(u+1),range(u+1),range(b+1)):
                # favorable R, unfavorable R, favorable failed approval, harmful F
                if X+Y+Z>u or X+Z<ta or r>tf:
                    continue
                a,w=X+Y,X+Z
                flags = [(i+j, a-i+j) for i in range(a+1) for j in range(u-a+1)]
                laws.append((X,Y,r,w,a,flags,X-2*Y+b-2*r))  # fee added after
            # Include internally inconsistent releases as well as consistent ones.
            reports = [(0,0,0,0), (1,1,0,0), (1,0,0,1), (0,1,1,0), (2,1,1,1)]
            for z,e,(dx,dy,fr,fs) in product(range(u+1), range(0,u+1), reports):
                filtered = [(r,w,a,V) for X,Y,r,w,a,flags,V in laws
                            if X>=dx and Y>=dy and r>=fr and b-r>=fs and
                            any(t==z and dist<=e for t,dist in flags)]
                for lo in range(n+1):
                    for hi in range(lo,n+1):
                        count += 1
                        truth = [(r,w,a,V) for r,w,a,V in filtered if lo<=r+w<=hi]
                        i,j = max(z-e,dx+dy),min(u,z+e)
                        rm,rp = fr,min(b-fs,tf)
                        g,k = max(ta,dx),u-dy
                        wm,wp = max(g,lo-rp),min(k,hi-rm)
                        assert bool(truth) == (i<=j and rm<=rp and wm<=wp)
                        if not truth:
                            continue
                        ok += 1
                        assert {(w,a) for r,w,a,V in truth} == set(product(range(wm,wp+1),range(i,j+1)))
                        for a in range(i,j+1):
                            pay = [V for r,w,A,V in truth if a==A]
                            assert min(pay)==3*max(dx,a+wm-u)-2*a+b-2*min(rp,hi-wm)
                            assert max(pay)==3*min(a-dy,wp)-2*a+b-2*max(rm,lo-wp)
                        rmin,rmax=max(rm,lo-k),min(rp,hi-g)
                        lines=((3*dx-2*j,0),(dx-2*u,2),(i-3*u,3))
                        def f(w):
                            return max(h+m*w for h,m in lines)
                        for fee in (0,1):
                            root=max([F(b-fee+f(g),2)]+[F(b-fee+h+m*lo,2+m) for h,m in lines])
                            for R in range(rmin,rmax+1):
                                val=min(V-fee for r,w,a,V in truth if r<=R)
                                assert val==b-fee-2*R+f(max(g,lo-R))
                                assert (val<0)==(R>root) and (val==0)==(R==root)
    return count,ok


def dot(row,x):
    return sum(a*b for a,b in zip(row,x))


def solve(rows):
    """Exact intersection of four boundary planes, fraction-free elimination."""
    mat=[list(a)+[b] for a,b in rows]
    for j in range(4):
        p=next((i for i in range(j,4) if mat[i][j]),None)
        if p is None:
            return None
        mat[p],mat[j]=mat[j],mat[p]
        for i in range(j+1,4):
            m,n=mat[j][j],mat[i][j]
            if n:
                mat[i]=[m*x-n*y for x,y in zip(mat[i],mat[j])]
    ans=[0]*4
    for j in range(3,-1,-1):
        ans[j]=F(mat[j][-1]-dot(mat[j][:4],ans),mat[j][j])
    return tuple(ans)


def vertices(u,z,e,lo,hi,x,y,r,s,ta,tf,extras=()):
    """Direct nonnegativity/observation restrictions in thousandths.
    Coordinates are good R, bad R, good failed approvals and harmful F.
    """
    b=1000-u
    rows=[((-1,0,0,0),-x), ((0,-1,0,0),-y), ((0,0,-1,0),0),
          ((1,1,1,0),u), ((0,0,0,-1),-r), ((0,0,0,1),b-s),
          ((-1,0,-1,0),-ta), ((0,0,0,1),tf),
          ((-1,-1,0,0),e-z), ((1,1,0,0),z+e),
          ((1,0,1,1),hi), ((-1,0,-1,-1),-lo)]
    ans=set()
    for planes in combinations(rows+list(extras),4):
        v=solve(planes)
        if v is not None and all(dot(a,v)<=bnd for a,bnd in rows):
            ans.add(v)
    return ans


BASE=(600,400,100,600,800,200,50,0,0,450,260)
SECOND=(500,300,50,500,700,180,40,20,300,375,325)


def value(v,u=600,weight=2):
    return (weight-1)*(dot((1,-2,0,-2),v)+1000-u)-50


def menus_and_sensitivity():
    menu=dict(A=((1,1,0,0),400),X=((1,0,0,0),330),R=((0,0,0,1),120),
              Q=((1,0,1,1),620),B=((1,0,1,0),500),J=((1,-2,0,0),190),
              T=((1,-2,0,-2),-50))
    all_vertices=vertices(*BASE,extras=menu.values())
    # Every vertex of every fiber occurs in this arrangement of planes.
    bounds={}
    for k in range(8):
        for keys in combinations(menu,k):
            pay=[value(v) for v in all_vertices if all(dot(menu[t][0],v)==menu[t][1] for t in keys)]
            bounds[frozenset(keys)]=min(pay),max(pay)
    assert len(bounds)==128
    good={S for S,(a,b) in bounds.items() if a>=0}
    assert {''.join(sorted(S)):bounds[S] for S in good if all(S-{t} not in good for t in S)} == {
        'AX':(20,400),'R':(70,460),'J':(20,440),'BQ':(110,460),'QX':(40,440),'T':(300,300)}
    bad=bounds.keys()-good
    assert {''.join(sorted(S)) for S in bad if all(S|{t} not in bad for t in menu.keys()-S)}=={'AB','AQ','BX'}
    # This population is interior. Level recovery on its fiber equals row-span recovery.
    exact={S for S,(a,b) in bounds.items() if a==b}
    assert {''.join(sorted(S)) for S in exact if all(S-{t} not in exact for t in S)}=={
        'ARX','JR','ABQX','T','BJQ'}
    cases=[(BASE[:9]+(0,400),-850,600),(BASE[:9]+(420,280),-370,600),
           (BASE,-270,600),(BASE[:2]+(0,)+BASE[3:],-220,500),
           (BASE[:5]+(0,0,0,0,450,260),-320,850),
           (BASE[:8]+(280,450,260),70,600),
           (BASE[:6]+(0,0,0,600,0),650,850),
           ((0,0,100,600,800,0,0,0,0,0,1000),-650,-250),
           ((1000,1000,0,600,800,200,50,0,0,0,0),-250,350),
           ((600,400,0,600,800,330,70,120,280,450,260),300,300),
           ((600,400,0,700,700,300,100,0,0,450,260),-50,50)]
    for release,l,h in cases:
        pay=[value(v,release[0]) for v in vertices(*release)]
        assert (min(pay),max(pay))==(l,h)


def pooled():
    # Pool the Cartesian product of the two independently enumerated vertex sets.
    # The convex hull of its two-dimensional image gives the whole feasible polygon.
    M=vertices(*BASE)
    N=vertices(*SECOND)
    y=lambda v: value(v,500,F(3,2))
    assert (min(map(y,N)),max(map(y,N)))==(-35,275)
    pts={(F(3*m[-1]+2*n[-1],5), F(3*value(m)+2*y(n),5)) for m,n in product(M,N)}
    for cap,target in [(46,330),(76,180),(106,60),(118,30),(133,0),(152,-38),(184,-102),(206,-146),(236,-176)]:
        lower=min(v for p,v in pts if p<=cap)
        for p,v in pts:
            if p<cap:
                for q,w in pts:
                    if cap<q:
                        lower=min(lower,v+(w-v)*(cap-p)/(q-p))
        assert lower==target


def exact_binomial(n,t,p):
    a,b=p.numerator,p.denominator-p.numerator
    tot=(a+b)**n
    term=b**n
    prev=0
    for j in range(t):
        prev+=term
        term=term*(n-j)*a//((j+1)*b)
    assert term==comb(n,t)*a**t*b**(n-t)
    return F(prev,tot),F(term,tot)


def single_audit():
    # Equal prior and the two conditional draws from the archive.
    s0,s1=F(3,8),F(1,2)
    D,c=F(24,25),F(1,100)
    def net(p):
        return D*sum(abs(p*q-(1-p)*r) for q,r in [(s1,s0),(1-s1,1-s0)])-c
    assert net(F(1,2))==F(11,100)
    assert s1/(s0+s1)==F(4,7) and (1-s1)/(2-s0-s1)==F(4,9)
    # The value gap is affine between these breakpoints.
    pmin,pmax=s0/(s0+s1),(1-s0)/(2-s0-s1)
    roots=[]
    for a,b in [(pmin,F(1,2)),(F(1,2),pmax)]:
        x,y=net(a)-abs(2*a-1),net(b)-abs(2*b-1)
        assert x*y<0
        roots.append(a-x*(b-a)/(y-x))
    assert roots==[F(7,16),F(123,224)]


def size_and_power():
    for err,n,k,tie,power0,power1 in [(0,707,222,843965,799319,800090),
            (5,1188,376,190379,799927,800167),(10,2397,762,613226,799877,800003)]:
        p,q=F(11,32)-F(err,1000),F(3,10)+F(err,1000)
        for N,want in [(n-1,power0),(n,power1)]:
            for t in (k-1,k):
                left,mass=exact_binomial(N,t,p)
                if left<=F(1,20)<=left+mass:
                    prob=(F(1,20)-left)/mass
                    u,v=exact_binomial(N,t,q)
                    assert round((u+prob*v)*10**6)==want
                    if N==n:
                        assert t==k and round(prob*10**6)==tie
                    break
            else:
                raise ArithmeticError('missing cutoff')
    for N,t,want in [(100,30,208405),(400,120,35696)]:
        assert round(sum(exact_binomial(N,t,F(11,32)))*10**6)==want


def count_switches(groups):
    # Rebuild every vote from the two signals. Use one-sided values at every
    # threshold because the difference is affine in between, even near q=1.
    starts=defaultdict(list)
    origin=F(3,4)
    direct=[0,0]
    review=[0,0]
    for cells in groups:
        pooled=tuple(map(sum,zip(*cells)))
        for sign,experiments,base in [(-1,[pooled],direct),(1,cells,review)]:
            for a,b in experiments:
                assert a>0 and b>0
                start=7*b/(3*a+7*b)
                if start<=origin:
                    base[0]+=a
                    base[1]+=b
                starts[max(origin,start)].append((sign*a,sign*b))
    assert direct==[F(9,10),F(4,5)] and review==[F(7,10),F(1,10)]
    A=B=0
    signs=[]
    for q in sorted(starts):
        for side in (0,1):
            if side:
                for a,b in starts[q]:
                    A+=a
                    B+=b
            gap=q*A-2*(1-q)*B
            if gap and (not signs or signs[-1]!=(gap>0)):
                signs.append(gap>0)
    assert A==B==0
    return len(signs)-1


def binary_bit(m):
    # Correlated construction
    b=[F(1,8**i) for i in range(m)]
    a=[F(1,16**i) for i in range(m)]
    groups=[[(F(1,5)*x/sum(a),F(7,10)*y/sum(b)),
             (F(7,10)*y/sum(b),F(1,10)*y/sum(b))] for x,y in zip(a,b)]
    groups.append([(F(1,20),F(3,20))])
    assert count_switches(groups)==2*m-1
    # Conditional independence. Compute the final main label by subtraction.
    labels=[]
    B,T=F(19,20),F(1)
    for i in range(1,m):
        nextT=F(97,100)-F(i-1,10000*m)
        L=F(1133,1000) if i==1 else 7*(T+nextT)/12
        M=B*(L-T)/(L-nextT)
        labels.append(((B-M)*L,B-M))
        B,T=M,nextT
    labels.extend([(B*T-F(1,20),B-F(3,20)),(F(1,20),F(3,20))])
    groups=[[(14*x/19,2*y/19),(5*x/19,17*y/19)] for x,y in labels]
    assert count_switches(groups)==2*m+1


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    total,valid=grid()
    menus_and_sensitivity()
    pooled()
    single_audit()
    size_and_power()
    for m in [*range(1,13),20,35,50]:
        binary_bit(m)
    print(f'PASS {total} four-unit releases ({valid} feasible), 128 measurement menus, '
          '11 sensitivity/enriched rows, 9 pooled caps, single audit, 3 exact test thresholds, '
          '15 label counts per bit construction.')
