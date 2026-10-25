import random, csv, sys, time
from fractions import Fraction as Fr
import gen, fine
from descent import descend, m12
from reduce import small_model, height
random.seed(7)
W=(2,2,3,3,4,6)
def H(xi): return max(abs(xi[i])**(1/W[i]) for i in range(6) if xi[i]!=0)
done=set(l.split(',')[0] for l in open('census_models.csv'))
cand=[]
for line in open('census_B4.txt'):
    xi=[int(v) for v in line.split(':')]
    if xi[0]==0 or m12(xi)==0: continue
    k=':'.join(map(str,xi))
    if k in done: continue
    cand.append(xi)
random.shuffle(cand)
out=csv.writer(open(sys.argv[1],'w')); out.writerow(['key','H','h_descent','h_alg','secs'])
n=0
for xi in cand:
    if gen.stratum([Fr(v) for v in xi])!='U' or fine.obstruction(xi): continue
    t=time.time(); q=descend(xi)
    if q is None: continue
    b,hl=small_model(q); out.writerow([':'.join(map(str,xi)),round(H(xi),3),height(q),height(b),round(time.time()-t,3)]); n+=1
    if n>=int(sys.argv[2]): break
