import sys
from resmin import is_resmin, descend, vp
import fastinv as FI
PR=(2,3,5,7)
def flush(key,hm,st,reps,out):
    # reps: list of coefficient tuples with h == hm
    best=None
    for q in reps:
        R=abs(FI.I6(q))
        if best is None or R<best[0]: best=(R,q)
    R,q=best
    resmin_any=False
    for q2 in reps:
        if abs(FI.I6(q2))!=R: continue
        if all(is_resmin(q2,p) for p in PR if R%(p**6)==0):
            resmin_any=True; break
    # minimal resultant value reachable from q
    m=q
    for p in PR:
        if R%(p**6)==0: m=descend(m,p)
    Rmin=abs(FI.I6(m))
    out.write(f"{key}\t{hm}\t{st}\t{len(reps)}\t{R}\t{Rmin}\t{int(resmin_any)}\t{','.join(map(str,q))}\n")
inp=open(sys.argv[1]); out=open(sys.argv[2],'w')
out.write("key\th_min\tstratum\tn_hmin_reps\tres_hmin\tres_min\thmin_model_is_resmin\tmodel\n")
key=None; reps=[]; hm=None; st=None; n=0
for line in inp:
    k,h,s,c=line.rstrip('\n').split('\t'); h=int(h)
    if k!=key:
        if key is not None: flush(key,hm,st,reps,out); n+=1
        key=k; hm=h; st=s; reps=[]
    if h<hm: hm=h; reps=[]
    if h==hm: reps.append(tuple(int(v) for v in c.split(',')))
    if n%500000==0 and n: print(n,file=sys.stderr); n+=1
flush(key,hm,st,reps,out)
