"""Check of the conventions for the multiple-fixed-point locus (Section 6.5).

For each map, the multiplicity class read off the invariants -- triple or higher if xi1 = xi2 = 0, double if xi1^3 = 6 xi2^2 otherwise, simple
otherwise -- is compared with the largest multiplicity of a root of the fixed-point quartic I = y f0 - x f1, factored exactly. The maps are random
ones, maps built with a double fixed point, and maps z + (alpha z + beta)/(z^2 + gamma) with a triple fixed point at infinity.
  PYTHONPATH=code/enumerate python3 code/checks/multiplicity_check.py
"""
import random, sympy as sp
import fastinv as FI, gen

x, y = sp.symbols('x y')

def multiplicity(q):
    c = q; f0 = c[0]*x**3 + c[1]*x**2*y + c[2]*x*y**2 + c[3]*y**3; f1 = c[4]*x**3 + c[5]*x**2*y + c[6]*x*y**2 + c[7]*y**3
    fl = sp.factor_list(sp.expand(y*f0 - x*f1))[1]
    return max(e for _, e in fl) if fl else 0

def from_invariants(xi):
    return 2 if (xi[1] == 0 and xi[2] == 0) else (1 if xi[1]**3 == 6*xi[2]**2 else 0)

def main(seed=11):
    rng = random.Random(seed); maps = [[rng.randint(-5, 5) for _ in range(8)] for _ in range(3000)]
    for _ in range(1200):                                   # a double fixed point at 0
        a, b, c, d, e = [rng.randint(-5, 5) for _ in range(5)]; maps.append([b + e, c + a, d, 0, e, b, c, d])
    for _ in range(600):                                    # a triple fixed point at infinity
        al, be, ga = [rng.randint(-6, 6) for _ in range(3)]; maps.append([1, 0, ga + al, be, 0, 1, 0, ga])
    n = agree = 0; counts = {}
    for q in maps:
        if FI.I6(q) == 0: continue
        m = multiplicity(q); want = 2 if m >= 3 else (1 if m == 2 else 0)
        n += 1; agree += from_invariants(gen.canonical(FI.inv(q))) == want; counts[want] = counts.get(want, 0) + 1
    print(f'{n} maps ({counts.get(0, 0)} simple, {counts.get(1, 0)} with a double fixed point, {counts.get(2, 0)} with a triple or higher one): '
          f'the invariant condition agrees with the exact factorisation on {agree}')

if __name__ == '__main__':
    main()
