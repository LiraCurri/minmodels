"""Sage baseline: from the descended model, DynamicalSystem.minimal_model() (Bruin-Molnar) then reduced_form() (Hutz-Stoll),
with the default options of Sage (passagemath 10.8). Writes one line per point as it goes.
Usage: sagevenv/bin/python sage_baseline.py points.tsv out.tsv [timeout_seconds]"""
import sys, time, csv
from sage.all__sagemath_schemes import *
import sage.all__sagemath_symbolics
from cysignals.alarm import alarm, AlarmInterrupt, cancel_alarm

inp, outp = sys.argv[1], sys.argv[2]
TO = int(sys.argv[3]) if len(sys.argv) > 3 else 120
P = ProjectiveSpace(QQ, 1, 'x,y'); x, y = P.gens()

def coeffs(f):
    F, G = f[0], f[1]
    v = [F.monomial_coefficient(x**3), F.monomial_coefficient(x**2*y), F.monomial_coefficient(x*y**2), F.monomial_coefficient(y**3),
         G.monomial_coefficient(x**3), G.monomial_coefficient(x**2*y), G.monomial_coefficient(x*y**2), G.monomial_coefficient(y**3)]
    den = lcm([QQ(a).denominator() for a in v]); v = [ZZ(a * den) for a in v]
    g = gcd(v); v = [a // g for a in v]
    first = next(a for a in v if a != 0)
    if first < 0: v = [-a for a in v]
    return v

done = set()
try:
    with open(outp) as fh:
        for r in csv.DictReader(fh, delimiter='\t'): done.add((r['sample'], r['key']))
except FileNotFoundError:
    with open(outp, 'w') as fh: fh.write('sample\tkey\th_minmodel\th_reduced\tt_minmodel\tt_reduced\tstatus\tmodel\n')
rows = list(csv.DictReader(open(inp), delimiter='\t'))
import os
MARK = outp + '.current'
if os.path.exists(MARK):                       # the previous run was killed by the watchdog while working on this point
    smp, key = open(MARK).read().split('\t')
    if (smp, key) not in done:
        with open(outp, 'a') as fh: fh.write(f"{smp}\t{key}\t\t\t\t\ttimeout_hard\t\n")
        done.add((smp, key))
for r in rows:
    if (r['sample'], r['key']) in done: continue
    with open(MARK, 'w') as fh: fh.write(f"{r['sample']}\t{r['key']}")
    c = [ZZ(a) for a in r['descended'].split(',')]
    f = DynamicalSystem_projective([c[0]*x**3 + c[1]*x**2*y + c[2]*x*y**2 + c[3]*y**3, c[4]*x**3 + c[5]*x**2*y + c[6]*x*y**2 + c[7]*y**3])
    hm = hr = tm = tr = ''; status = 'ok'; model = ''
    try:
        alarm(TO); t = time.time()
        m = f.minimal_model(); tm = round(time.time() - t, 3)
        vm = coeffs(m); hm = max(abs(a) for a in vm)
        t = time.time()
        try:
            red = m.reduced_form()
        except ValueError:                       # 'increase precision': one retry with a higher precision, as Sage suggests
            red = m.reduced_form(prec=1000); status = 'ok_prec1000'
        g = red[0] if isinstance(red, tuple) else red
        tr = round(time.time() - t, 3); cancel_alarm()
        v = coeffs(g); hr = max(abs(a) for a in v); model = ','.join(map(str, v))
    except AlarmInterrupt:
        status = 'timeout'
    except Exception as e:
        cancel_alarm(); status = ('error:' + type(e).__name__ + ':' + str(e)[:80]).replace('\t', ' ').replace('\n', ' ')
    with open(outp, 'a') as fh:
        fh.write(f"{r['sample']}\t{r['key']}\t{hm}\t{hr}\t{tm}\t{tr}\t{status}\t{model}\n")
if os.path.exists(MARK): os.remove(MARK)
