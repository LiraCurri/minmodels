import random, csv, sys, time
from fractions import Fraction as Fr
import gen, fine
from descent import descend, m12
from reduce import small_model, height
random.seed(42)
W=(2,2,3,3,4,6)
def H(xi): return max(abs(xi[i])**(1/W[i]) for i in range(6) if xi[i]!=0)
pts={0:[],1:[],2:[]}
for line in open('census_B4.txt'):
    xi=[int(v) for v in line.split(':')]
    if xi[0]==0 or m12(xi)==0: continue
    if gen.stratum([Fr(v) for v in xi])!='U': continue
    if fine.obstruction(xi): continue
    h=H(xi); sh=0 if h<=2 else (1 if h<=3 else 2)
    pts[sh].append(xi)
print({k:len(v) for k,v in pts.items()},file=sys.stderr)
sample=pts[0]+random.sample(pts[1],1500)+random.sample(pts[2],1500)
out=csv.writer(open(sys.argv[1],'w')); out.writerow(['key','H','h_descent','h_alg','secs'])
for xi in sample:
    t=time.time(); q=descend(xi)
    if q is None: out.writerow([':'.join(map(str,xi)),round(H(xi),3),'',''  ,'']); continue
    b,hl=small_model(q); out.writerow([':'.join(map(str,xi)),round(H(xi),3),height(q),height(b),round(time.time()-t,3)])
