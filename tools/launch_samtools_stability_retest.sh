#!/usr/bin/env bash
set -euo pipefail
ROOT=${1:?Usage: launch_samtools_stability_retest.sh NEW_ABSOLUTE_ROOT}
case "$ROOT" in
    /home/bigssd/wzs_data/samtools_bench/stability_retest_*) ;;
    *) printf '%s\n' 'Refusing an unexpected experiment directory' >&2; exit 1 ;;
esac
test -d "$ROOT/scripts"
test ! -e "$ROOT/results.tsv"
cd "$ROOT"
nohup env LC_ALL=C python3 -u scripts/bench_samtools_stability_retest.py \
    --root "$ROOT" > driver.log 2>&1 < /dev/null &
PID=$!
sleep 2
if ! kill -0 "$PID" 2>/dev/null; then
    tail -n 25 driver.log
    exit 1
fi
printf 'Started PID=%s root=%s\n' "$PID" "$ROOT"
