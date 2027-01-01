#!/bin/sh
# Repeats a few short pieces of the runs (a minute or two). Every line must contain DONE and not NOT-DONE.
set -e
cd "$(dirname "$0")"
export TLIM=600 KV=.002 IVM=1e-6
{
  MU1=.01 RB0=.003 WP=0 ./vx 3 2 0 3.5 5 1 3 0 1 0 1
  MU1=.01 RB0=.003 WP=0 ./vx 2 2 0 8 9.5 0 .1 0 1 .1 1
  RUNS=1 MU1=.01 RB0=.00001 ./vx0 7 2 0 .1 .15 .5 .88 0 .99 .01 .1
  STRIP=1 SUB=1 MU1=.001 RB0=3e-5 KV=.0002 ./vx0 3 2 0 .1 .125 .88 .97 0 1 0 1
} 2>/dev/null | tee sample.txt
if grep -q NOT-DONE sample.txt; then echo FAILED; exit 1; fi
[ "$(grep -c ' DONE' sample.txt)" = 4 ]
