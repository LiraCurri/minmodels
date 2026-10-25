import sys, itertools, math
from fractions import Fraction as Fr
from math import gcd
import fastinv as FI
W=(2,2,3,3,4,6)
def m12(x): return Fr(1,3)*x[0]**2*x[1]+x[0]*x[4]-x[3]**2
def stratum(x):
    x0,x1,x2,x3,x4,x5=x
    z=lambda *v: all(t==0 for t in v)
    if z(x0,x1,x3,x4,x5) and x2!=0: return "L6"
    if z(x0,x2,x3,x4,x5) and x1!=0: return "L7"
    if z(x2,x3,x5) and x0*x1+3*x4==0: return "L4"
    if z(x0,x3,x4,x5): return "L5"
    if z(x2,x3): return "L1"
    if x5==0 and 3*m12(x)==0 and x0**2*x2+Fr(1,2)*x0*x1*x3-3*x3*x4==0 and x0*x1*x4-x0*x2*x3-Fr(1,2)*x1*x3**2+3*x4**2==0: return "L2"
    if z(x0,x1,x4): return "L3"
    return "U"
def vp(n,p):
    v=0
    while n%p==0: n//=p; v+=1
    return v
def canonical(xi):
    xi=[Fr(v) for v in xi]
    sup=[i for i in range(6) if xi[i]!=0]
    g=0
    for i in sup: g=gcd(g,W[i])
    e=[W[i]//g for i in range(6)]
    # candidate primes: 2,3 (denominators) and primes dividing gcd of numerators
    primes={2,3}
    gn=0
    for i in sup: gn=gcd(gn,abs(xi[i].numerator))
    n=gn; p=2
    while p*p<=n:
        if n%p==0:
            primes.add(p)
            while n%p==0: n//=p
        p+=1
    if n>1: primes.add(n)
    mu=Fr(1)
    for p in primes:
        v=max(-((vp(xi[i].numerator,p)-vp(xi[i].denominator,p))//e[i]) for i in sup)  # ceil(-val/e) = -floor(val/e)
        # careful: val = vp(num)-vp(den); need v = max ceil(-val/e)
        if v: mu*=Fr(p)**v
    rep=[xi[i]*mu**e[i] for i in range(6)]
    out=[]
    for r in rep:
        assert r.denominator==1, (xi,rep)
        out.append(r.numerator)
    # sign: first coordinate with odd effective weight positive
    for i in sup:
        if e[i]%2==1:
            if out[i]<0: out=[(-1)**e[j]*out[j] for j in range(6)]
            break
    return out
def run(hmax, lo, hi, outfn):
    f=open(outfn,'w')
    rng=range(-hmax,hmax+1)
    cnt=0
    for c0 in range(lo,hi):
        for rest in itertools.product(rng,repeat=7):
            q=(c0,)+rest
            m=max(abs(c) for c in q)
            if m==0: continue
            fnz=next(c for c in q if c!=0)
            if fnz<0: continue
            g=0
            for c in q: g=gcd(g,abs(c))
            if g!=1: continue
            if FI.I6(q)==0: continue
            xi=FI.inv(q)
            key=canonical(xi); st=stratum([Fr(v) for v in xi])
            f.write(f"{':'.join(map(str,key))}\t{m}\t{st}\t{','.join(map(str,q))}\n"); cnt+=1
    f.close(); print(outfn,cnt,file=sys.stderr)
if __name__=="__main__":
    hmax=int(sys.argv[1]); lo=int(sys.argv[2]); hi=int(sys.argv[3]); run(hmax,lo,hi,sys.argv[4])
