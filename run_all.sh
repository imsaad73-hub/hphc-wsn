#!/bin/bash
# Regenerates every link-level result (seeds 1-30). Tuning used seeds 9001-9010 only.
cd "$(dirname "$0")"; mkdir -p results; J=results/jobs.txt; : > $J
ALL="HPHC LEACH HEED PEGASIS CBB CTPA MSSO EEMCR CHUANG"; S=$(seq 1 30)
side(){ python3 -c "print(round(1000*($1/256)**.5,1))"; }
for n in 64 128 256 512; do L=$(side $n); for p in $ALL; do for s in $S; do echo "steady $p $n $L $s"; echo "life $p $n $L $s"; done; done; done >> $J
for f in 0.1 0.2 0.3 0.4 0.5; do for s in $S; do for p in $ALL; do echo "fail $p 256 1000 $s f=$f tag=orig"; [ $p != HPHC ] && echo "fail $p 256 1000 $s f=$f rec=1 tag=rec"; done; done; done >> $J
# area failures: the 30% of nodes nearest to a random point
for s in $S; do for p in $ALL; do echo "fail $p 256 1000 $s f=0.3 area=1 tag=area"; [ $p != HPHC ] && echo "fail $p 256 1000 $s f=0.3 area=1 rec=1 tag=arearec"; done; done >> $J
for v in "map=1 tag=randmap" "ea=0 tag=noenergy" "lambda=0 tag=noposition" "fb=0 tag=nofallback"; do for s in $S; do echo "steady HPHC 256 1000 $s $v"; echo "life HPHC 256 1000 $s $v"; echo "fail HPHC 256 1000 $s f=0.3 $v"; done; done >> $J
for n in 100 150 200 300 400; do L=$(side $n); for p in HPHC CBB CTPA CHUANG; do for s in $S; do echo "steady $p $n $L $s tag=anyn"; done; done; done >> $J
for v in "sigma=2 tag=sigma2" "sigma=6 tag=sigma6" "epoch=10 tag=epoch10" "epoch=40 tag=epoch40" "epoch=80 tag=epoch80"; do for p in $ALL; do for s in $S; do echo "steady $p 256 1000 $s $v"; echo "life $p 256 1000 $s $v"; done; done; done >> $J
for p in $ALL; do for s in $S; do echo "steady $p 256 800 $s tag=dense"; echo "steady $p 256 1150 $s tag=sparse"; done; done >> $J
for n in 64 256; do L=$(side $n); for s in $S; do echo "embed HPHC $n $L $s tag=hilbert"; echo "embed HPHC $n $L $s map=1 tag=random"; done; done >> $J
# position error: RMS error in metres of the coordinates each protocol sees; radio links keep the true positions
for e in 15 30 60 90 125 250; do for s in $S; do for p in HPHC PEGASIS CBB MSSO EEMCR CHUANG; do echo "steady $p 256 1000 $s poserr=$e tag=pos$e"; done; for p in HPHC EEMCR; do echo "life $p 256 1000 $s poserr=$e tag=pos$e"; done; echo "fail HPHC 256 1000 $s f=0.3 poserr=$e tag=pos$e"; done; done >> $J
xargs -P${JOBS:-2} -L1 ./sim < $J > results/raw.csv
# scaling of the random-label control
for n in 64 128 512; do L=$(side $n); for s in $S; do echo "steady HPHC $n $L $s map=1 tag=randmap"; done; done > results/jobs2.txt
xargs -P${JOBS:-2} -L1 ./sim < results/jobs2.txt >> results/raw.csv

# numerical check of the length theorem: placement n seed dead-fraction max-error (in units of L/sqrt(n))
for p in uniform cluster grid line; do for n in 64 100 128 256 300 512 1000 1024 2048 3000 4096; do for s in $(seq 1 20); do for f in 0 0.3; do echo "$p $n $s $f 0"; done; done; done; done > results/jobs_bound.txt
for p in uniform cluster; do for e in 0.25 0.5 1 2 4 8; do for s in $(seq 1 20); do echo "$p 1024 $s 0 $e"; done; done; done >> results/jobs_bound.txt
xargs -P${JOBS:-2} -L1 ./bound < results/jobs_bound.txt > results/raw_bound.csv
# tree length of HPHC and of the hypercube of Chuang et al. on the same layouts
for p in uniform cluster line; do for n in 64 128 256 512 1024 2048; do for s in $(seq 1 20); do echo $p $n $s; done; done; done > results/jobs_length.txt
xargs -P${JOBS:-2} -L1 ./length < results/jobs_length.txt > results/raw_length.csv
# deployment drawn in Fig. 1
./dump 64 500 1 > results/layout_hphc.csv; ./dump 64 500 1 1 > results/layout_random.csv
