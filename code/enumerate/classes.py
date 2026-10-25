import sys, collections
# input: tsv key\th\tstratum\tcoeffs ; output: classes with h_min, stratum, record counts
cls={}
for line in open(sys.argv[1]):
    key,h,st,_=line.rstrip('\n').split('\t'); h=int(h)
    c=cls.get(key)
    if c is None: cls[key]=[h,st,1]
    else:
        c[2]+=1
        if h<c[0]: c[0]=h
        if c[1]!=st: print("STRATUM CONFLICT",key,c[1],st,file=sys.stderr)
tab=collections.Counter((c[0],c[1]) for c in cls.values())
strata=["U","L1","L2","L3","L4","L5","L6","L7"]
hs=sorted({k[0] for k in tab})
print("classes by h_min and stratum:")
print("h   "+"".join(f"{s:>9}" for s in strata)+"    total")
for h in hs:
    row=[tab[(h,s)] for s in strata]; print(f"{h:<4}"+"".join(f"{v:>9}" for v in row)+f"{sum(row):>9}")
tot=[sum(tab[(h,s)] for h in hs) for s in strata]
print("all "+"".join(f"{v:>9}" for v in tot)+f"{sum(tot):>9}")
if len(sys.argv)>2:
    with open(sys.argv[2],'w') as f:
        f.write("key\th_min\tstratum\tn_records\n")
        for k,c in cls.items(): f.write(f"{k}\t{c[0]}\t{c[1]}\t{c[2]}\n")
