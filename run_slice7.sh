#!/bin/sh
lo=$1; hi=$2
./m3census 7 $lo $hi 2>>data/census/B7s/counts.txt | awk -F: -v seed=$((1000+lo)) 'BEGIN{srand(seed)} {
  a0=($1<0)?-$1:$1; a1=($2<0)?-$2:$2; a2=($3<0)?-$3:$3; a3=($4<0)?-$4:$4; a4=($5<0)?-$5:$5; a5=($6<0)?-$6:$6;
  if ((a0>36||a1>36||a2>216||a3>216||a4>1296||a5>46656) && rand()<0.001) print }' > data/census/B7s/s_$lo.txt
