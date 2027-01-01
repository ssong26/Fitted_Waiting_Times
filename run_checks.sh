#!/bin/sh
# Small computations that belong to the proof, and the coverage check of the logs. A few minutes.
set -e
cd "$(dirname "$0")"
mkdir -p outputs
for f in cert_region2 identities gap1_check range2 tail_interval jcheck; do
  python3 checks/$f.py > outputs/$f.txt
  tail -n 1 outputs/$f.txt
done
rm -f outputs/coverage.txt
cov() { echo "== $1" >> outputs/coverage.txt; python3 window/cover.py "$1" "logs/$1.log" >> outputs/coverage.txt || { echo "COVERAGE INCOMPLETE: $1, see outputs/coverage.txt"; exit 1; }; }
for k in main win strip corner u25; do cov $k; done
if grep -q NOT-DONE logs/z.log || [ "$(grep -c '^DONE' logs/z.log)" != 12 ]; then echo "z.log is not complete"; exit 1; fi
python3 tests/cover_test.py window/cover.py logs > outputs/cover_test.txt || { echo "cover.py accepts a damaged log"; exit 1; }
echo "COVERAGE COMPLETE"
