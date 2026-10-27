import csv, sys, math, random
import numpy as np
from fractions import Fraction as Fr
W=(2,2,3,3,4,6)
def vp(n,p):
    if n==0: return -1          # zero gets its own value (it used to share 12 with 'divisible by p^12')
    n=abs(n); v=0
    while n%p==0 and v<12: n//=p; v+=1
    return v
def I6xi(x):
    x0,x1,x2,x3,x4,x5=[Fr(v) for v in x]
    return Fr(1,8)*x1**3+Fr(1,384)*x0**2*x1-Fr(3,4)*x2**2+Fr(3,16)*x1*x4+Fr(1,256)*x3**2-Fr(3,16)*x2*x3-Fr(1,64)*x0*x4+Fr(1,8)*x5
def feats(xi):
    x=xi
    H=max(abs(x[i])**(1/W[i]) for i in range(6) if x[i]!=0)
    f=[]
    f+= [math.copysign(math.log1p(abs(v)),v) for v in x]            # signed logs
    f+= [x[i]/H**W[i] for i in range(6)]                             # weight-zero coords
    f+= [math.log(H)]
    m12=Fr(1,3)*x[0]**2*x[1]+x[0]*x[4]-x[3]**2
    I6=I6xi(x)
    M3=x[0]**2*x[1]+3*x[0]*x[4]-3*x[3]**2      # = 3*m12, an integer (m12.numerator is 3*m12 when m12 has denominator 3)
    f+= [math.copysign(math.log1p(abs(float(m12))),float(m12)) if m12!=0 else 0.0]
    f+= [math.log1p(abs(float(I6)))]
    for p in (2,3,5,7):
        f+= [vp(x[i],p) for i in range(6)]
        I6s=I6*768; assert I6s.denominator==1   # lcm of the denominators of I6 in Eq. (3) of [m3] is 768
        f+= [vp(M3,p), vp(I6s.numerator,p)]
    f+= [x[i]%8 for i in range(6)] + [x[i]%9 for i in range(6)]
    f+= [int(x[0]>0), int(float(m12)>0)]
    return f
NAMES=([f'slog_xi{i}' for i in range(6)]+[f'nz_xi{i}' for i in range(6)]+['logH','slog_m12','log_I6']
       +sum([[f'v{p}_xi{i}' for i in range(6)]+[f'v{p}_3m12',f'v{p}_768I6'] for p in (2,3,5,7)],[])
       +[f'xi{i}_mod8' for i in range(6)]+[f'xi{i}_mod9' for i in range(6)]+['xi0_pos','m12_pos'])
if __name__=="__main__":
    random.seed(1)
    keep_neg=float(sys.argv[2])
    X=[];y=[];h=[];ks=[]
    for i,line in enumerate(open(sys.argv[1])):
        if i==0: continue
        key,hm,st,n,rh,rm,flag,model=line.rstrip('\n').split('\t')
        if st!='U': continue
        flag=int(flag)
        if flag==1 and random.random()>keep_neg: continue
        xi=[int(v) for v in key.split(':')]
        X.append(feats(xi)); y.append(1-flag); h.append(int(hm)); ks.append(key)
    np.savez_compressed(sys.argv[3], X=np.array(X,dtype=np.float32), y=np.array(y), h=np.array(h), keys=np.array(ks))
    print(len(y), sum(y))
