#!/bin/sh
# Reproduces every computation.  Needs Python 3 with mpmath, numpy, sympy, and a C++17 compiler.  PY, CXX and JOBS can be overridden.
cd "$(dirname "$0")" || exit 1
unset PYTHONOPTIMIZE
export PY=${PY:-python3} CXX=${CXX:-c++}; JOBS=${JOBS:-8}; mkdir -p logs; 
step() { log=$1; shift; if "$@" > "logs/$log.txt" 2>&1; then echo "ok      $log: $(tail -n 1 "logs/$log.txt" | cut -c1-140)"; else touch "logs/$log.failed"; echo "FAILED  $log: $*"; tail -n 3 "logs/$log.txt"; fi; }
if [ "$1" = one ]; then shift; step "$@"; exit 0; fi
rm -f logs/*.failed logs/*.txt
N="4 5 6 7 8 9 10"
[ "$1" = regenerate ] && for n in $N; do echo "generate_n$n $PY code/generate.py $n"; done | xargs -P "$JOBS" -L 1 "./$(basename "$0")" one
step compile "$CXX" -O2 -ffp-contract=off -std=c++17 -pthread -o independent/crit independent/crit.cpp
{ for n in 10 9 8 7 6 5 4; do echo "verify_n$n $PY code/verify.py $n"; echo "check2_n$n $PY independent/check2.py $n"; echo "prop4_n$n $PY independent/prop4.py $n certs/n$n.json"
    [ $n = 4 ] || echo "prop5_n$n $PY independent/prop5.py $n certs/n$n.json"; done
  echo "crit_n7 ./independent/crit 7 1.8401650 0.0004 2"; echo "crit_n6 ./independent/crit 6 1.8123675 0.001 1"; echo "crit_n5 ./independent/crit 5 1.7726095 0.003 1"; echo "crit_n4 ./independent/crit 4 1.7107584 0.008 1"
  echo "controls $PY code/controls.py"; echo "derivatives $PY code/derivatives.py"; echo "exact $PY code/exact.py"; } | xargs -P "$JOBS" -L 1 "./$(basename "$0")" one
have=$(ls logs/*.txt | grep -vc generate_)   # 35 checks must have run
if ls logs/*.failed > /dev/null 2>&1 || [ "$have" != 35 ]; then echo "SOME CHECK FAILED ($have of 35 ran)"; exit 1; fi
echo "ALL CHECKS PASSED"
