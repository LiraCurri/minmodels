import random, time, csv, sys
from math import gcd
import fastinv as FI, gen, reduce as R
random.seed(21)
def rand_map(T):
    while True:
        q=[random.randint(-T,T) for _ in range(8)]
        if max(abs(v) for v in q)!=T: continue
        g=0
        for v in q: g=gcd(g,abs(v))
        if g!=1 or FI.I6(q)==0: continue
        if next(v for v in q if v) <0: q=[-v for v in q]
        return q
out=csv.writer(open(sys.argv[1],'w')); out.writerow(['T','key','h_start','h_locus','h_d2','h_d3','secs'])
for T in (10,30,100,300,1000):
    for _ in range(int(sys.argv[2])):
        q=rand_map(T); key=':'.join(map(str,gen.canonical(FI.inv(q))))
        t=time.time(); b,hl=R.small_model(q,use_local=False)
        b2=R.local_search(b,depth=2); b3=R.local_search(b2,depth=3); dt=time.time()-t
        out.writerow([T,key,T,hl,R.height(b2),R.height(b3),round(dt,3)])
