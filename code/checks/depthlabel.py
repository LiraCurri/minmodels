import random, csv, sys
import reduce as R
random.seed(7)
out=csv.writer(open('depth_labels.csv','w')); out.writerow(['key','h_min','h_locus','depth_needed'])
for i,line in enumerate(open('perclass_h4.tsv')):
    if i==0: continue
    key,hm,st,n,rh,rm,flag,model=line.rstrip('\n').split('\t')
    if st!='U' or flag!='0': continue
    hm=int(hm); q=[int(v) for v in model.split(',')]
    s=R.scramble(q); b,hl=R.small_model(s,use_local=False)
    dn=None
    for depth in (1,2,3,4):
        bb=R.local_search(b,depth=depth)
        if R.height(bb)==hm: dn=depth; break
    out.writerow([key,hm,hl,dn if dn else 99])
