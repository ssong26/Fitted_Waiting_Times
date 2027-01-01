#!/bin/sh
# z.sh THREADS : Proposition on the time after s=10 (errors .006 as in the text; C* <= .315; zeta=1/(6vZ) <= .2778 in region I, Z <= .6 in region II)
cd "$(dirname "$0")"; T=${1:-2}
./z1 .006 0 .88 10 .315 0 .2778 0 $T && ./z2 .006 0 .88 10 .315 0 .6 0 $T && ./z2 .006 .88 1 9.4 .315 0 .6 0 $T
