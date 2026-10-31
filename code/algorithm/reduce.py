import math, random, itertools
from fractions import Fraction as Fr
from math import gcd
import fastinv as FI
from resmin import conj, descend, vp
# ---- binary forms as coefficient lists c[i] for x^(n-i) y^i
def deriv(f, var):
    n=len(f)-1
    if var=='x': return [ (n-i)*f[i] for i in range(n) ]
    else:        return [ i*f[i] for i in range(1,n+1) ]
def mul(f,g):
    out=[0]*(len(f)+len(g)-1)
    for i,a in enumerate(f):
        for j,b in enumerate(g): out[i+j]+=a*b
    return out
def add(f,g,s=1): return [a+s*b for a,b in zip(f,g)]
def transvectant(f,g,r):
    m=len(f)-1; n=len(g)-1
    c=Fr(math.factorial(m-r)*math.factorial(n-r), math.factorial(m)*math.factorial(n))
    tot=None
    for j in range(r+1):
        df=f
        for _ in range(r-j): df=deriv(df,'x')
        for _ in range(j): df=deriv(df,'y')
        dg=g
        for _ in range(j): dg=deriv(dg,'x')
        for _ in range(r-j): dg=deriv(dg,'y')
        term=[Fr(v)*(-1)**j*math.comb(r,j) for v in mul(df,dg)]
        tot=term if tot is None else add(tot,term)
    return [c*v for v in tot]
def IJ(q):
    c0,c1,c2,c3,c4,c5,c6,c7=q
    # I = y f0 - x f1 : coefficients of x^4..y^4 ; f0 = c0 x^3 + c1 x^2 y + c2 x y^2 + c3 y^3
    I=[-c4, c0-c5, c1-c6, c2-c7, c3]
    J=[3*c0+c5, 2*(c1+c6), c2+3*c7]
    return I,J
def covariant_points(q):
    I,J=IJ(q)
    u1=J; u2=transvectant(I,J,2); u3=transvectant(u1,u2,1)
    quads=[u1,u2,u3,add(u1,u2),add(u1,u3),add(u2,u3)]
    pts=[]
    for a,b,c in quads:
        a,b,c=float(a),float(b),float(c)
        D=b*b-4*a*c
        if a!=0 and D<0: pts.append(complex(-b/(2*a), math.sqrt(-D)/(2*abs(a))))
    # Julia point of I: the weighted hyperbolic centroid of the roots, x = sum t Re / sum t, y = sqrt(sum t |a-x|^2 / sum t),
    # with weights t_j = 1/|I'(a_j)|. In floating point, and clamped at |I'| = 1e-12, so ill-conditioned at a multiple root.
    import numpy as np
    roots=np.roots([float(v) for v in I]) if I[0]!=0 else np.roots([float(v) for v in I[1:]])
    if len(roots)>=2:
        dI=np.polyder(np.array([float(v) for v in I]))
        t=np.array([1.0/max(abs(np.polyval(dI,r)),1e-12) for r in roots])
        x=float(np.sum(t*roots.real)/np.sum(t)); y=math.sqrt(max(float(np.sum(t*(abs(roots-x)**2))/np.sum(t)),1e-12))
        pts.append(complex(x,y))
    return pts
def to_fundamental(z):
    """return M=(a,b,c,d) in SL2(Z) with M z in the standard fundamental domain"""
    a,b,c,d=1,0,0,1
    for _ in range(200):
        n=round(z.real)
        z=z-n; a,b=a-n*c,b-n*d
        if abs(z)<1-1e-12:
            z=-1/z; a,b,c,d=-c,-d,a,b
        else: break
    return (a,b,c,d)
def height(q): return max(abs(v) for v in q)
GENS=[(1,1,0,1),(1,-1,0,1),(0,-1,1,0),(-1,0,0,1),(1,0,1,1),(1,0,-1,1)]
def pmoves(p): return [(p,a,0,1) for a in range(p)]+[(1,0,0,p)]
# Step 4 follows [m3, arXiv:2610.33990v1, Alg. 7.1(4)] by default (STEP4 = 'v1'): the point built from the roots of the fixed-point quartic I is
# used only when I has no repeated root, decided exactly by its discriminant, and the covariant points are computed with 60 significant digits
# when a coefficient exceeds 1e9. STEP4 = 'float' is the implementation used for the runs before the rebase to arXiv v1: double precision, and that
# point always used, with |I'(alpha)| bounded below by 1e-12.
STEP4 = 'v1'

def quartic_repeated_root(I):
    """True when the binary quartic I (coefficients of x^4 .. y^4, integers) has a repeated root, at infinity included: 4 i^3 = j^2 for its
    classical invariants i, j (Janson, Sec. 9), i.e. its discriminant vanishes"""
    a0, a1, a2, a3, a4 = (int(v) for v in I)
    i = 12*a0*a4 - 3*a1*a3 + a2*a2
    j = 72*a0*a2*a4 - 27*a0*a3*a3 - 27*a1*a1*a4 + 9*a1*a2*a3 - 2*a2**3
    return 4*i**3 == j*j

def covariant_points_v1(q):
    """step 4's covariant points as specified in [m3, arXiv v1, Alg. 7.1(4)]. Returns (points, the function moving a point into the fundamental domain)."""
    import mpmath as mp
    import step4_variants as V
    use_mp = height(q) > 10**9
    with mp.workdps(V.HP_DIGITS):
        I, quads = V._quads(q)
        pts = V._quad_points(quads, use_mp)
        if not quartic_repeated_root(I):
            z = V._julia_point_I(I, use_mp)
            if z is not None: pts.append(z)
    return pts, (V.to_fundamental_hp if use_mp else to_fundamental)

def reduce_inf(q):
    """step 4: move covariant points into the fundamental domain, then greedy + short words"""
    best=q
    if STEP4 == 'v1': pts, fundamental = covariant_points_v1(q)
    elif STEP4 == 'float': pts, fundamental = covariant_points(q), to_fundamental
    else: raise ValueError(f"STEP4 must be 'v1' or 'float', not {STEP4!r}")
    for z in pts:
        M=fundamental(z)
        for cand in (conj(q,*M), conj(q,M[3],-M[1],-M[2],M[0])):
            if height(cand)<height(best): best=cand
    improved=True
    while improved:
        improved=False
        for M in GENS:
            c=conj(best,*M)
            if height(c)<height(best): best=c; improved=True
    # words of length <= 4
    cur=best
    for L in (2,3,4):          # all words of length <= 4  [m3, Alg. 7.1(4)]
        for word in itertools.product(GENS,repeat=L):
            c=cur
            for M in word: c=conj(c,*M)
            if height(c)<height(best): best=c
    return best
def local_search(q,depth=2):
    """First-improvement variant of step 5 (our first implementation; not the published rule): breadth-first over the eleven moves
    (z+1, z-1, -1/z, -z and the seven conjugations at p = 2, 3), and at the first depth containing a smaller model, move to the last such
    model found there; repeat while the height decreases. Kept for the comparison in Section 5.1 and as the final search of the repair."""
    best=q; moves=GENS[:4]+pmoves(2)+pmoves(3)
    while True:
        frontier=[best]; seen={tuple(best)}; found=None
        for _ in range(depth):
            nxt=[]
            for s in frontier:
                for M in moves:
                    c=conj(s,*M); t=tuple(c)
                    if t in seen: continue
                    seen.add(t); nxt.append(c)
                    if height(c)<height(best): found=c
            frontier=nxt
            if found: break
        if found is None: return best
        best=found
def local_search_best(q, depth=3):
    """Step 5 as published in [m3, Alg. 7.1]: search the whole depth-3 neighbourhood with the eleven moves (z+1, z-1, -1/z, -z and the
    seven conjugations at p = 2, 3), keep the smallest model found, and repeat from it while the naive height decreases. Terminates because
    every repetition lowers a positive integer. Returns (model, number of models examined)."""
    moves = GENS[:4] + pmoves(2) + pmoves(3); best = q; nodes = 0
    while True:
        frontier = [best]; seen = {tuple(best)}; cand = best
        for _ in range(depth):
            nxt = []
            for s in frontier:
                for M in moves:
                    c = conj(s, *M); t = tuple(c)
                    if t in seen: continue
                    seen.add(t); nxt.append(c)
                    if height(c) < height(cand): cand = c
            frontier = nxt
        nodes += len(seen) - 1
        if height(cand) >= height(best): return best, nodes
        best = cand
def bad_primes(q):
    """primes p with p^6 | Res(q), found by factoring Res with PARI"""
    import cypari2; pari=cypari2.Pari()
    R=abs(FI.I6(q))
    if R==1: return []
    F=pari.factor(R)
    return [int(F[0][i]) for i in range(len(F[0])) if int(F[1][i])>=6]
def small_model(q, use_local=True, step5='published'):
    """Steps 2-5 of Algorithm A = [m3, Alg. 7.1] from an arbitrary model q of the class. Returns (model, height after step 4).
    use_local=False stops after step 4. step5='published' (default) is step 5 as published (local_search_best); step5='first' is the
    first-improvement variant (local_search) that produced the h_alg column of the stored pipeline and deep-search files."""
    m=q
    for p in bad_primes(q): m=descend(m,p)
    R=abs(FI.I6(m))
    cands=[m]
    # step 3: minimal-resultant locus: models of equal resultant within distance 3 at every prime p with p^2 | Res  [m3, Alg. 7.1(3)]
    Rm=abs(FI.I6(m))
    import cypari2; pari=cypari2.Pari()
    F=pari.factor(Rm) if Rm>1 else None
    locus_primes=[int(F[0][i]) for i in range(len(F[0])) if int(F[1][i])>=2] if F is not None else []
    seen={tuple(m)}
    for p in locus_primes:
        frontier=list(cands)
        for _ in range(3):
            nxt=[]
            for s in frontier:
                for M in pmoves(p):
                    c=conj(s,*M)
                    if abs(FI.I6(c))==Rm and tuple(c) not in seen: seen.add(tuple(c)); cands.append(c); nxt.append(c)
            frontier=nxt
    best=None
    for c in cands:
        r=reduce_inf(c)
        if best is None or height(r)<height(best): best=r
    h_locus=height(best)
    if use_local:
        if step5 == 'published': best = local_search_best(best, depth=3)[0]      # [m3, Alg. 7.1(5)]
        elif step5 == 'first': best = local_search(best, depth=3)                # first-improvement variant
        else: raise ValueError(f"step5 must be 'published' or 'first', not {step5!r}")
    return best, h_locus
def scramble(q, size=12, rng=random):
    while True:
        a,b,c,d=[rng.randint(-size,size) for _ in range(4)]
        if a*d-b*c==1: return conj(q,a,b,c,d)
if __name__=="__main__":
    random.seed(0)
    q=[4,4,-1,3,0,4,4,3]   # Example 8.2, h_min 4
    s=scramble(q); print("scrambled height",height(s), s)
    b,hl=small_model(s); print("reduced:",b,"height",height(b),"(on-locus best",hl,")")
    q=[4,3,6,-3,1,0,3,-2]  # Hidalgo-Quispe model h=6
    s=scramble(q); b,hl=small_model(s); print("HQ:",b,height(b),hl)
