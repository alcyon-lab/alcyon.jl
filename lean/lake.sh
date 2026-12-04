#!/usr/bin/env bash
# Run lake for alcyon's Lean project (lean/) with every cache inside this folder: Mathlib's
# downloaded .olean cache and lake's own cache go to lean/.cache instead of ~/.cache. The
# toolchain is the one pinned in lean/lean-toolchain (installed by elan in ~/.elan).
#
#   lean/lake.sh exe cache get      # once: Mathlib's compiled files
#   lean/lake.sh build              # the specifications and checkers
#   lean/lake.sh env lean FILE      # check one certificate
set -euo pipefail
LEANROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export XDG_CACHE_HOME="$LEANROOT/.cache"
export MATHLIB_CACHE_DIR="$LEANROOT/.cache/mathlib"
export LAKE_CACHE_DIR="$LEANROOT/.cache/lake"
cd "$LEANROOT"
exec lake "$@"
