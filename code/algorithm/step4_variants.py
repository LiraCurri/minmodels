"""Variants of step 4 (reduction at infinity) of Algorithm A, for the experiments requested in review.

reduce.py implements step 4 in double precision, and its covariant points include a point built from the roots of the fixed-point quartic I
with weights 1/|I'(alpha)|, which is undefined at a multiple root (cutoff 1e-12). This module provides:

  covariant_points_hp(q)      step 4's covariant points as specified in [m3, Alg. 7.1(4)]: 60 significant digits when a coefficient exceeds 1e9
  phi2_star(q)                the dynatomic form of period two, Phi_2^* = (y F_2 - x G_2) / (y f_0 - x f_1), of degree 6, exactly
  hs_covariant_point(F)       the covariant point of Hutz and Stoll [Sec. 3] of a stable real binary form F: the unique minimiser over the upper half
                              plane of R(F, t + u j) = prod_k (|alpha_k - t|^2 + u^2) / u (one factor 1/u for each root at infinity)
  covariant_points_phi2(q, mode)
                              mode 'replace': the covariant points of the quadratics, with the point of I replaced by the covariant point of Phi_2^*
                              mode 'add':     the covariant points of the earlier implementation of reduce.py (STEP4 = 'float', which keeps the point of I with
                                              bounded weights at a repeated root), with the covariant point of Phi_2^* added. On the locus,
                                              'replace' is step 4 as published (STEP4 = 'v1') plus Phi_2^*, in double precision; the paper
                                              reports 'replace'
  small_model_variant(q, variant)
                              steps 2-4 of Algorithm A with step 4's covariant points given by the variant ('v1' = reduce.py as published, 'float' = its
                              earlier implementation, 'hp', 'replace',
                              'add'); returns (model after step 4, height after step 4)

The rest of step 4 (the move into the fundamental domain, the greedy descent and the words of length at most 4) is that of reduce.reduce_inf.
"""
import itertools, math
from fractions import Fraction as Fr
import mpmath as mp
import reduce as R

HP_DIGITS = 60
HP_THRESHOLD = 10 ** 9


# ---------------------------------------------------------------- roots of an integer polynomial, with their multiplicities
def roots_exact_multiplicity(coeffs):
    """the complex roots of the integer polynomial sum coeffs[i] x^(n-i), each repeated by its multiplicity: an exact square-free
    decomposition (sympy.sqf_list), then the roots of each square-free part at HP_DIGITS digits, where the root finder converges quickly"""
    import sympy as sp
    x = sp.symbols('x'); n = len(coeffs) - 1
    P = sp.Poly(sum(int(c) * x ** (n - i) for i, c in enumerate(coeffs)), x)
    out = []
    for f, e in sp.sqf_list(P)[1]:
        cs = [int(c) for c in f.all_coeffs()]
        if len(cs) < 2: continue
        rts = mp.polyroots([mp.mpf(c) for c in cs], maxsteps=500, extraprec=2 * HP_DIGITS)
        out += [r for r in rts for _ in range(e)]
    return out


# ---------------------------------------------------------------- high precision, as specified in [m3, Alg. 7.1(4)]
def _quad_points(quads, use_mp):
    pts = []
    for a, b, c in quads:
        a, b, c = Fr(a), Fr(b), Fr(c)
        D = b * b - 4 * a * c                                    # exact
        if a != 0 and D < 0:
            if use_mp:
                pts.append(mp.mpc(-mp.mpf(b.numerator) / b.denominator / (2 * mp.mpf(a.numerator) / a.denominator),
                                  mp.sqrt(-mp.mpf(D.numerator) / D.denominator) / (2 * abs(mp.mpf(a.numerator) / a.denominator))))
            else:
                pts.append(complex(-float(b) / (2 * float(a)), math.sqrt(-float(D)) / (2 * abs(float(a)))))
    return pts

def _julia_point_I(I, use_mp):
    """the point of reduce.covariant_points built from the roots of I with weights 1/|I'(alpha)|; at 60 digits when use_mp"""
    coeffs = list(I) if I[0] != 0 else list(I[1:])
    if len(coeffs) < 3: return None
    if use_mp:
        roots = roots_exact_multiplicity(coeffs)
        if len(roots) < 2: return None                           # as in reduce.covariant_points: fewer than two finite roots, no point
        dI = [(len(I) - 1 - i) * I[i] for i in range(len(I) - 1)]
        t = [1 / max(abs(mp.polyval([mp.mpf(v) for v in dI], r)), mp.mpf(10) ** (-HP_DIGITS + 10)) for r in roots]
        x = sum(ti * mp.re(r) for ti, r in zip(t, roots)) / sum(t)
        y = mp.sqrt(max(sum(ti * abs(r - x) ** 2 for ti, r in zip(t, roots)) / sum(t), mp.mpf(10) ** (-HP_DIGITS + 10)))
        return mp.mpc(x, y)
    import numpy as np
    roots = np.roots([float(v) for v in coeffs])
    if len(roots) < 2: return None                               # as in reduce.covariant_points (e.g. I = c y^4 on the cusp line)
    dI = np.polyder(np.array([float(v) for v in I]))
    t = np.array([1.0 / max(abs(np.polyval(dI, r)), 1e-12) for r in roots])
    x = float(np.sum(t * roots.real) / np.sum(t)); y = math.sqrt(max(float(np.sum(t * (abs(roots - x) ** 2)) / np.sum(t)), 1e-12))
    return complex(x, y)

def _quads(q):
    I, J = R.IJ(q)
    u1 = J; u2 = R.transvectant(I, J, 2); u3 = R.transvectant(u1, u2, 1)
    return I, [u1, u2, u3, R.add(u1, u2), R.add(u1, u3), R.add(u2, u3)]

def covariant_points_hp(q):
    """reduce.covariant_points, at 60 significant digits when a coefficient of q exceeds 1e9, as specified in [m3, Alg. 7.1(4)]"""
    use_mp = R.height(q) > HP_THRESHOLD
    with mp.workdps(HP_DIGITS):
        I, quads = _quads(q)
        pts = _quad_points(quads, use_mp)
        z = _julia_point_I(I, use_mp)
        if z is not None: pts.append(z)
    return pts

def to_fundamental_hp(z):
    """reduce.to_fundamental, in the precision of z"""
    if not isinstance(z, mp.mpc): return R.to_fundamental(z)
    with mp.workdps(HP_DIGITS):
        a, b, c, d = 1, 0, 0, 1
        for _ in range(400):
            n = int(mp.nint(mp.re(z)))
            z = z - n; a, b = a - n * c, b - n * d
            if abs(z) < 1 - mp.mpf(10) ** (-HP_DIGITS + 10):
                z = -1 / z; a, b, c, d = -c, -d, a, b
            else: break
    return (a, b, c, d)


# ---------------------------------------------------------------- the dynatomic form of period two
def _evalform(cs, X, Y):
    """the binary form sum cs[i] X^(n-i) Y^i at the forms X, Y (coefficient lists)"""
    n = len(cs) - 1; out = None
    for i, c in enumerate(cs):
        if c == 0: continue
        term = [c]
        for _ in range(n - i): term = R.mul(term, X)
        for _ in range(i): term = R.mul(term, Y)
        out = term if out is None else R.add(out, term)
    return out if out is not None else [0] * (n * (len(X) - 1) + 1)

def phi2_star(q):
    """Phi_2^*(phi) = (y F_2 - x G_2)/(y f_0 - x f_1), a binary form of degree 6 (coefficients of x^6 .. y^6), exactly"""
    import sympy as sp
    f0, f1 = list(q[:4]), list(q[4:])
    F2, G2 = _evalform(f0, f0, f1), _evalform(f1, f0, f1)
    phi2 = R.add([0] + F2, G2 + [0], -1)                       # y F_2 - x G_2, degree 10
    phi1 = R.add([0] + f0, f1 + [0], -1)                       # y f_0 - x f_1, degree 4
    x = sp.symbols('x')
    P2 = sp.Poly(sum(int(c) * x ** (10 - i) for i, c in enumerate(phi2)), x, domain='QQ')
    P1 = sp.Poly(sum(int(c) * x ** (4 - i) for i, c in enumerate(phi1)), x, domain='QQ')
    Q, Rm = sp.div(P2, P1)
    if not Rm.is_zero: raise ArithmeticError('Phi_1 does not divide Phi_2')
    cq = [Fr(int(c.p), int(c.q)) for c in Q.all_coeffs()]      # x^deg .. x^0
    out = [Fr(0)] * (6 - (len(cq) - 1)) + cq                    # pad: roots at infinity
    den = 1
    for c in out: den = den * c.denominator // math.gcd(den, c.denominator)
    out = [int(c * den) for c in out]; g = 0
    for c in out: g = math.gcd(g, c)
    return [c // g for c in out]

def is_stable(F):
    """no root (at infinity included) of multiplicity >= deg/2, decided exactly"""
    import sympy as sp
    n = len(F) - 1; x = sp.symbols('x')
    k_inf = next(i for i, c in enumerate(F) if c != 0)          # multiplicity of the root at infinity
    if 2 * k_inf >= n: return False
    P = sp.Poly(sum(c * x ** (n - i) for i, c in enumerate(F)), x)
    m = math.ceil(n / 2)                                        # a root of multiplicity >= m is a common root of P, P', ..., P^(m-1)
    G = P
    for _ in range(m - 1): G = sp.gcd(G, G.diff(x))
    return G.degree() <= 0

def hs_covariant_point(F):
    """the covariant point of Hutz and Stoll of the stable real binary form F (coefficient list), as a complex number in the upper half plane"""
    import numpy as np
    from scipy.optimize import minimize
    n = len(F) - 1; k_inf = next(i for i, c in enumerate(F) if c != 0)
    with mp.workdps(HP_DIGITS):
        roots = roots_exact_multiplicity(F[k_inf:])
    a = np.array([float(mp.re(r)) for r in roots]); b = np.array([float(mp.im(r)) for r in roots])
    def f(v):                                                    # log R(F, t + u j), u = exp(s): one -log u per root, infinite ones included
        t, s = v; u2 = math.exp(2 * s)
        return float(np.sum(np.log((a - t) ** 2 + b ** 2 + u2))) - n * s
    s0 = math.log(float(np.mean(np.abs(b))) + float(np.std(a)) + 1.0)
    r = minimize(f, x0=[float(np.mean(a)), s0], method='BFGS', options=dict(gtol=1e-10, maxiter=2000))
    return complex(r.x[0], math.exp(r.x[1]))


# ---------------------------------------------------------------- step 4 with a chosen set of covariant points
def covariant_points_phi2(q, mode='replace'):
    I, quads = _quads(q)
    pts = _quad_points(quads, use_mp=False) if mode == 'replace' else list(R.covariant_points(q))
    F = phi2_star(q)
    if is_stable(F): pts.append(hs_covariant_point(F))
    return pts

def reduce_inf_variant(q, points_fn, fundamental_fn):
    """reduce.reduce_inf with the covariant points and the move into the fundamental domain given"""
    best = q
    for z in points_fn(q):
        M = fundamental_fn(z)
        for cand in (R.conj(q, *M), R.conj(q, M[3], -M[1], -M[2], M[0])):
            if R.height(cand) < R.height(best): best = cand
    improved = True
    while improved:
        improved = False
        for M in R.GENS:
            c = R.conj(best, *M)
            if R.height(c) < R.height(best): best = c; improved = True
    cur = best
    for L in (2, 3, 4):
        for word in itertools.product(R.GENS, repeat=L):
            c = cur
            for M in word: c = R.conj(c, *M)
            if R.height(c) < R.height(best): best = c
    return best

def small_model_variant(q, variant='float'):
    """steps 2-4 of Algorithm A with the given step 4: 'float' (reduce.py), 'hp', 'replace', 'add'. Returns (model, height after step 4)."""
    if variant in ('float', 'v1'):                                   # step 4 of reduce.py, in the implementation before the rebase or as in arXiv v1
        saved = R.STEP4; R.STEP4 = variant
        try: return R.small_model(q, use_local=False)
        finally: R.STEP4 = saved
    saved = R.STEP4; R.STEP4 = 'float'                              # the other variants change only the covariant points of the float implementation
    fns = {'hp': (covariant_points_hp, to_fundamental_hp),
           'replace': (lambda m: covariant_points_phi2(m, 'replace'), R.to_fundamental),
           'add': (lambda m: covariant_points_phi2(m, 'add'), R.to_fundamental)}[variant]
    original = R.reduce_inf
    R.reduce_inf = lambda m: reduce_inf_variant(m, *fns)
    try:
        return R.small_model(q, use_local=False)
    finally:
        R.reduce_inf = original; R.STEP4 = saved
