import sys
from math import gcd
import fastinv as FI
def subst(f,a,b,c,d):
    # f = [c0,c1,c2,c3] coeffs of c0 x^3 + c1 x^2 y + c2 x y^2 + c3 y^3 ; return f(ax+by, cx+dy)
    # powers of (ax+by) and (cx+dy)
    P=[[1],[a,b],[a*a,2*a*b,b*b],[a**3,3*a*a*b,3*a*b*b,b**3]]
    Q=[[1],[c,d],[c*c,2*c*d,d*d],[c**3,3*c*c*d,3*c*d*d,d**3]]
    out=[0,0,0,0]
    for i in range(4):
        coef=f[i]
        if coef==0: continue
        p=P[3-i]; q=Q[i]
        for j,pj in enumerate(p):
            for k,qk in enumerate(q):
                out[j+k]+=coef*pj*qk
    return out
def conj(q,a,b,c,d):
    f0=q[:4]; f1=q[4:]
    F0=subst(f0,a,b,c,d); F1=subst(f1,a,b,c,d)
    num=[d*x-b*y for x,y in zip(F0,F1)]
    den=[-c*x+a*y for x,y in zip(F0,F1)]
    g=0
    for v in num+den: g=gcd(g,abs(v))
    r=[v//g for v in num+den]
    fnz=next(v for v in r if v!=0)
    if fnz<0: r=[-v for v in r]
    return r
def vp(n,p):
    v=0
    while n and n%p==0: n//=p; v+=1
    return v
def is_resmin(q,p):
    """True if ord_p Res(q) cannot be lowered by a neighbour in the tree"""
    r0=vp(abs(FI.I6(q)),p)
    if r0<6: return True
    for a in range(p):
        if vp(abs(FI.I6(conj(q,p,a,0,1))),p)<r0: return False
    if vp(abs(FI.I6(conj(q,1,0,0,p))),p)<r0: return False
    return True
def descend(q,p):
    """greedy descent in T_p; returns model with minimal ord_p Res"""
    cur=q; r=vp(abs(FI.I6(q)),p)
    while r>=6:
        best=None
        for M in [(p,a,0,1) for a in range(p)]+[(1,0,0,p)]:
            n=conj(cur,*M); rn=vp(abs(FI.I6(n)),p)
            if rn<r: best=n; r=rn; break
        if best is None: break
        cur=best
    return cur
if __name__=="__main__":
    # sanity: Example 8.2
    q=[4,4,-1,3,0,4,4,3]; print(FI.I6(q), [is_resmin(q,p) for p in (2,3,5,7)])
    q2=[1,2,-1,6,0,1,2,3]; print(FI.I6(q2), [is_resmin(q2,p) for p in (2,3,5,7)])
    print(descend(q,2))
    # conjugation sanity: invariants scale by det^w
    import gen
    print(gen.canonical(FI.inv(conj([2,3,-1,-3,1,2,-3,1],2,1,1,1)))==gen.canonical(FI.inv([2,3,-1,-3,1,2,-3,1])))
