#!/usr/bin/env bash
# Run Julia for this repository with a hard memory cap, so a heavy install or
# precompile cannot exhaust the machine's RAM. If the cap is hit, only this
# Julia process is killed. At most JL_SLOTS (default 2) such processes run at
# a time; further callers wait for a free slot.
#
#   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
#
# Environment overrides: JL_MEM (default 6G), JL_SLOTS (default 2),
# JL_PRECOMPILE_TASKS (default 2).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MEM="${JL_MEM:-6G}"
SLOTS="${JL_SLOTS:-2}"
LOCKDIR="$ROOT/.julia-depot/locks"
mkdir -p "$LOCKDIR"

# Take the first free slot (an flock on a lock file); poll until one is free.
# The lock is held by the open file descriptor, which the Julia process inherits,
# so it is released when Julia exits, however it exits.
slot=""
while [ -z "$slot" ]; do
    for i in $(seq 1 "$SLOTS"); do
        exec {fd}>"$LOCKDIR/slot-$i"
        if flock -n "$fd"; then slot=$i; break; fi
        exec {fd}>&-
    done
    [ -z "$slot" ] && sleep 5
done

exec systemd-run --user --scope -q -p MemoryMax="$MEM" -p MemorySwapMax=0 \
    env JULIA_DEPOT_PATH="$ROOT/.julia-depot" \
        JULIA_NUM_PRECOMPILE_TASKS="${JL_PRECOMPILE_TASKS:-2}" \
        JULIA_PKG_PRECOMPILE_AUTO=1 \
    julia --heap-size-hint="${MEM}" "$@"
