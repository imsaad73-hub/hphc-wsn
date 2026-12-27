#!/bin/bash
# Packet-level cross-check (ns-3.41, IEEE 802.15.4). Seeds are the same deployments as in run_all.sh.
cd "$(dirname "$0")"; J=results/jobs_ns3.txt; : > $J; ALL="HPHC LEACH HEED PEGASIS CBB CTPA MSSO EEMCR CHUANG"
for s in $(seq 1 10); do for p in $ALL; do echo "$p 256 1000 $s 20 1"; for w in 0.25 4; do echo "$p 128 707.1 $s 20 $w"; done; done; done >> $J
for s in $(seq 1 30); do for p in $ALL; do echo "$p 64 500 $s 20 1"; echo "$p 128 707.1 $s 20 1"; done; done >> $J
xargs -P${JOBS:-2} -L1 ./ns3_check < $J > results/raw_ns3.csv
