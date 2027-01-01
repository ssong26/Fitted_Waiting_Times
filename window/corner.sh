#!/bin/sh
# corner.sh LOG TLIM THREADS : the two corners 2<=u<=2.5, P<=1e-3*min(rb,1-rb), for (C1) and (C2).  Check the log with  cover.py corner LOG
# (i) .9<=eta<=1.1, window up to max(14,ln(1/eps)+12);  (ii) eta<=.003, window up to max(14,ln(1/eps)+20).
# Chart 4 checks eta<=ET1 only on boxes with rb<=.01 or rb>=.99: these are run separately (needed only for rb<=RB0 or rb>=1-RB0).
cd "$(dirname "$0")"; L=$1; export TLIM=$2 PCOR=.001; T=${3:-2}; A=".1177 .2031"; rm -f "$L"
run(){ # C BOX
  c=$1; shift; o=$(KV=$K ./vx $c $T 0 $* 2>/dev/null | tail -1); echo "R${RUNS:-0} C$c $*|$o|$TLIM" >> "$L"; }
for r in 0 1; do
  if [ $r = 1 ]; then export RUNS=1; else unset RUNS; fi
  export SEND=12 K=.002; unset ET0 ET1 RB0 MU1 SUB
  for j in ".1177 .14 .9 1" ".1177 .14 1 1.1" ".14 .17 .9 1" ".14 .17 1 1.1" ".17 .2031 .9 1" ".17 .2031 1 1.1"; do run 0 $j 0 1 0 .003; done
  export SEND=20 ET0=.0001 ET1=.0003 RB0=.0003 MU1=.001 SUB=1 K=.02
  run 4 $A 0 .1 0 .009 0 .001; run 4 $A 0 .1 .991 1 0 .001; run 4 $A 0 .1 0 1 0 .001
  run 3 $A 0 .003 0 1 0 .001; run 7 $A 0 .003 0 1 .001 .1; run 2 $A 0 .003 0 1 .1 1; run 0 $A 0 .003 0 1 0 1
  export K=.2; run 5 $A 0 .003 0 .1 0 .001; run 6 $A 0 .003 0 .1 0 .001
done
