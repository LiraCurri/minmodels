import sys, time
from fine import obstruction, hilbert, factor_primes
W=(2,2,3,3,4,6)
def stratum_int(x):
    x0,x1,x2,x3,x4,x5=x
    z=lambda *v: all(t==0 for t in v)
    if z(x0,x1,x3,x4,x5) and x2: return "L6"
    if z(x0,x2,x3,x4,x5) and x1: return "L7"
    if z(x2,x3,x5) and x0*x1+3*x4==0: return "L4"
    if z(x0,x3,x4,x5): return "L5"
    if z(x2,x3): return "L1"
    if x5==0 and x0*x0*x1+3*x0*x4-3*x3*x3==0 and 6*x0*x0*x2+3*x0*x1*x3-18*x3*x4==0 and 2*x0*x1*x4-2*x0*x2*x3-x1*x3*x3+6*x4*x4==0: return "L2"
    if z(x0,x1,x4): return "L3"
    return "U"
def L2fine(xi):
    a=-2*xi[0]; b=2*(xi[0]*xi[1]-3*xi[4])
    if a==0 or b==0: return True
    return all(hilbert(a,b,p)==1 for p in sorted({0,2}|factor_primes(a)|factor_primes(b)))
out=open(sys.argv[2],'w'); t=time.time(); n=0
for line in open(sys.argv[1]):
    xi=[int(v) for v in line.split(':')]
    st=stratum_int(xi)
    if st=='U': S=obstruction(xi); fine=int(not S); Ss=','.join(map(str,S))
    elif st=='L2': fine=int(L2fine(xi)); Ss=''
    else: fine=1; Ss=''
    H=max(abs(xi[i])**(1/W[i]) for i in range(6) if xi[i])
    out.write(f"{line.strip()}\t{st}\t{fine}\t{Ss}\t{H:.4f}\n"); n+=1
print(n, round(time.time()-t), 's', file=sys.stderr)
