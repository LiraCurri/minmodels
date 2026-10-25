"""Explicit descent (Prop. 3.6 of the M3 paper): fine generic moduli point -> cubic map over Q."""
from fractions import Fraction as Fr
from math import gcd
import cypari2, sys
import fastinv as FI, gen
from reduce import transvectant, mul, add, IJ, small_model, height
pari=cypari2.Pari()
def pairing4(I,Q):   # (I,Q)_4 for quartics -> scalar
    return transvectant(I,Q,4)[0]
def m12(x): return Fr(1,3)*x[0]**2*x[1]+x[0]*x[4]-x[3]**2
def conic_point(xi):
    x0=Fr(xi[0]); m=m12(xi); m3=int(3*m)
    # -3 xi0 a^2 - 6 xi0^2 b^2 - 2(3 m12) c^2 = 0
    G=pari.matdiagonal([int(-3*x0), int(-6*x0*x0), -2*m3])
    sol=pari.qfsolve(G)
    if isinstance(sol,int) or sol.type()!='t_COL': return None
    a,b,c=[Fr(int(v)) for v in sol]
    if c==0:
        return None
    return a,b,c
def isqrt_exact(n):
    if n<0: return None
    r=int(n**0.5)
    while r*r>n: r-=1
    while (r+1)*(r+1)<=n: r+=1
    return r if r*r==n else None
def descend(xi):
    xi=[Fr(v) for v in xi]
    x0,x1,x2,x3,x4,x5=xi
    if x0==0 or m12(xi)==0: return None
    u1=[Fr(1),Fr(0),x0/2]; e=[Fr(0),Fr(1),Fr(0)]; f=[Fr(1),Fr(0),-x0/2]
    s=isqrt_exact(int(-2*x0)) if (-2*x0).denominator==1 else None
    if s is not None:
        # isotropic plane: v=(s,1) isotropic in (alpha,beta) coords; w = e + t v with <w,w> = m12/xi0
        t=(Fr(-1,2)-m12(xi)/x0)/s
        al,be=Fr(1)+t*s, t
    else:
        pt=conic_point(xi)
        if pt is None: return None
        a,b,c=pt; al,be=a/c,b/c
    u2=[x3/x0*u+al*ee+be*ff for u,ee,ff in zip(u1,e,f)]
    u3=transvectant(u1,u2,1)
    T={(1,1):x3,(1,2):x0*x1/3+x4,(1,3):Fr(0),(2,2):x0*x2/3+x1*x3/2,(2,3):x5,(3,3):-x0**2*x2/6-x0*x1*x3/12+x3*x4/2}
    us={1:u1,2:u2,3:u3}
    basis=[[Fr(int(i==j)) for i in range(5)] for j in range(5)]
    rows=[];rhs=[]
    for (k,l),t in T.items():
        Q=mul(us[k],us[l]); rows.append([pairing4(B,Q) for B in basis]); rhs.append(t)
    # solve 6x5 system over Q via PARI (matsolve on a square subsystem then verify)
    M=pari.matrix(6,5,[str(v) for r in rows for v in r]); R=pari.vector(6,[str(v) for v in rhs]).mattranspose()
    sol=pari.matsolvemod if False else None
    try:
        X=pari.matsolve(pari.matrix(5,5,[str(v) for r in rows[:5] for v in r]), pari.vector(5,[str(v) for v in rhs[:5]]).mattranspose())
    except Exception as ex:
        return None
    I=[Fr(str(v)) for v in X[0]]
    # verify 6th equation
    if sum(c_*v for c_,v in zip(rows[5],I))!=rhs[5]: return None
    # phi = (x u1 + dI/dy) / (y u1 - dI/dx) ; coefficients as cubics
    J=u1
    dIy=[i*I[i] for i in range(1,5)]            # d/dy: coefficient of x^{4-i}y^{i-1}
    dIx=[(4-i)*I[i] for i in range(0,4)]        # d/dx: coefficient of x^{3-i}y^{i}
    xJ=[J[0],J[1],J[2],Fr(0)]; yJ=[Fr(0),J[0],J[1],J[2]]
    num=[p+q for p,q in zip(xJ,dIy)]; den=[p-q for p,q in zip(yJ,dIx)]
    coeffs=num+den
    L=1
    for v in coeffs: L=L*v.denominator//gcd(L,v.denominator)
    ints=[int(v*L) for v in coeffs]
    g=0
    for v in ints: g=gcd(g,abs(v))
    ints=[v//g for v in ints]
    if next(v for v in ints if v)<0: ints=[-v for v in ints]
    return ints
if __name__=="__main__":
    # tests: the HQ point and Example 8.2
    for key in ([-72,-10,42,-1008,48,-86400],[8,0,0,20,-2,2],[128,48,108,-1312,-6784,164608]):
        q=descend(key)
        print(key,"->",q, "height",height(q) if q else None)
        if q:
            ok = gen.canonical(FI.inv(q))==list(key); print("  invariants match:",ok)
            b,hl=small_model(q); print("  reduced:",b,"height",height(b))
