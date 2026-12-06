#!/bin/sh
set -eu
cd "$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
T50_GAP=${T50_GAP:-gap}
mkdir -p output/transitive50/logs
case "${1:-verify}" in
 verify)
  "$T50_GAP" -q --quitonbreak output/transitive50/verify_saved50.g > output/transitive50/logs/reload.log 2>&1
  cat output/transitive50/logs/reload.log
  ;;
 regressions)
  mkdir -p output/transitive50/regression_data/affine
  for t50_script in run_regressions run_two_regressions run_affine_regression; do
   "$T50_GAP" -q --quitonbreak "output/transitive50/$t50_script.g" > "output/transitive50/logs/$t50_script.log" 2>&1
   tail -n 1 "output/transitive50/logs/$t50_script.log"
  done
  ;;
 rebuild)
  mkdir -p rebuild/output/transitive50/data rebuild/output/transitive50/logs
  cp output/transitive50/*.g rebuild/output/transitive50/
  cd rebuild
  "$T50_GAP" -q --quitonbreak output/transitive50/run_construct.g > output/transitive50/logs/construction.log 2>&1
  "$T50_GAP" -q --quitonbreak output/transitive50/verify_saved50.g > output/transitive50/logs/reload.log 2>&1
  cat output/transitive50/logs/reload.log
  ;;
 *) printf '%s\n' 'Usage: sh run_all.sh [verify|regressions|rebuild]' >&2;exit 2;;
esac
