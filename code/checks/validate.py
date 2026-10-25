import random, sys, time, csv
from reduce import small_model, scramble, height
random.seed(3)
rows=[]
for i,line in enumerate(open('perclass_h4.tsv')):
    if i==0: continue
    key,hm,st,n,rh,rm,flag,model=line.rstrip('\n').split('\t')
    if st!='U': continue
    rows.append((key,int(hm),int(flag),[int(v) for v in model.split(',')]))
random.shuffle(rows)
sample=[]; cnt={}
for r in rows:
    k=(r[1],r[2])
    cap={ (1,1):150,(2,1):300,(3,1):300,(4,1):300,(3,0):50,(4,0):300 }.get(k,0)
    if cnt.get(k,0)<cap: sample.append(r); cnt[k]=cnt.get(k,0)+1
print("sample",cnt,file=sys.stderr)
out=csv.writer(open(sys.argv[1],'w')); out.writerow(['key','h_min','flag','h_scrambled','h_locus','h_final','ok_locus','ok_final','secs'])
for key,hm,flag,model in sample:
    s=scramble(model); t=time.time()
    b,hl=small_model(s); dt=time.time()-t
    out.writerow([key,hm,flag,height(s),hl,height(b),int(hl==hm),int(height(b)==hm),round(dt,3)])
