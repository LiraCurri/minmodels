from fractions import Fraction as Fr
def hilbert(a,b,p):
    if p==0: return -1 if (a<0 and b<0) else 1
    def vp(n):
        v=0
        while n%p==0: n//=p; v+=1
        return v,n
    va,ua=vp(a); vb,ub=vp(b)
    if p!=2:
        leg=lambda u: pow(u%p,(p-1)//2,p); s=1
        if (va*vb)%2==1 and p%4==3: s=-s
        if vb%2==1 and leg(ua)==p-1: s=-s
        if va%2==1 and leg(ub)==p-1: s=-s
        return s
    eps=lambda u: ((u-1)//2)%2; om=lambda u: ((u*u-1)//8)%2
    return -1 if (eps(ua)*eps(ub)+va*om(ub)+vb*om(ua))%2 else 1
def factor_primes(n):
    n=abs(n); ps=set(); p=2
    while p*p<=n:
        if n%p==0:
            ps.add(p)
            while n%p==0: n//=p
        p+=1 if p==2 else 2
    if n>1: ps.add(n)
    return ps
def m12(xi): return Fr(1,3)*xi[0]**2*xi[1]+xi[0]*xi[4]-xi[3]**2
def obstruction(xi):
    """obstruction set of (-m12,-2xi0) for a generic point; [] = fine"""
    x0=xi[0]; m=m12(xi)
    if x0==0 or m==0: return []
    a=int(-3*m); b=-2*x0            # (-m12,b) = (-3m12,b)(3,b)
    places=sorted({0,2,3}|factor_primes(a)|factor_primes(b))
    return [p for p in places if hilbert(a,b,p)*hilbert(3,b,p)==-1]
