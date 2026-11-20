#!/usr/bin/env bash
# Run Julia for this repository with a hard memory cap, so a heavy install or
# precompile cannot exhaust the machine's RAM. If the cap is hit, only this
# Julia process is killed.
#
#   test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
#
# Environment overrides: JL_MEM (default 6G), JL_PRECOMPILE_TASKS (default 2).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MEM="${JL_MEM:-6G}"
exec systemd-run --user --scope -q -p MemoryMax="$MEM" -p MemorySwapMax=0 \
    env JULIA_DEPOT_PATH="$ROOT/.julia-depot" \
        JULIA_NUM_PRECOMPILE_TASKS="${JL_PRECOMPILE_TASKS:-2}" \
        JULIA_PKG_PRECOMPILE_AUTO=1 \
    julia --heap-size-hint="${MEM}" "$@"
