#!/bin/sh
# Complete degree-52 construction from scratch. usage: sh run52.sh OUTDIR [GAP]
OUT=$1; GAP=${2:-gap}; W=5
mkdir -p $OUT/logs
job() { # name gap-code
  printf 'OUT:="%s";;\n%s\n' "$OUT" "$2" > $OUT/$1.g
  "$GAP" -q -b -o 1500m $OUT/$1.g < /dev/null > $OUT/logs/$1.log 2>&1
}
date > $OUT/logs/times
# phase 1: pair tops (4 workers), two-block kernels (1), families F, Q, T-multi (1)
job P0 'TOPS:=[96,92,88,84,80,76,72,68,64,60,56,52,48,44,40,36,32,28,24,20,16,12,8,4];; Read("s52_P.g");' &
job P1 'TOPS:=[95,91,87,83,79,75,71,67,63,59,55,51,47,43,39,35,31,27,23,19,15,11,7,3];; Read("s52_P.g");' &
job P2 'TOPS:=[94,90,86,82,78,74,70,66,62,58,54,50,46,42,38,34,30,26,22,18,14,10,6,2];; Read("s52_P.g");' &
job P3 'TOPS:=[93,89,85,81,77,73,69,65,61,57,53,49,45,41,37,33,29,25,21,17,13,9,5,1];; Read("s52_P.g");' &
job T0 'LS:=Filtered([1..96],i->not ForAny(AllBlocks(TransitiveGroup(26,i)),b->Length(b)=2));; LS:=LS{[1,3..Length(LS)-(Length(LS)+1) mod 2]};; Read("s52_T.g");' &
job T1 'LS:=Filtered([1..96],i->not ForAny(AllBlocks(TransitiveGroup(26,i)),b->Length(b)=2));; LS:=LS{[2,4..Length(LS)-Length(LS) mod 2]};; Read("s52_T.g");' &
job FQ 'Read("s52_FQ.g");' &
wait
date >> $OUT/logs/times
# phase 2: labels of pair groups with several pair systems
for r in 0 1 2 3 4; do job L$r "LW_R:=$r;; LW_M:=$W;; Read(\"s52_labels.g\");" & done
wait
date >> $OUT/logs/times
job A "LW_M:=$W;; Read(\"s52_assemble.g\");"
date >> $OUT/logs/times
