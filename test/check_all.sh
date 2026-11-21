#!/usr/bin/env bash
# Runs every check of the repository, in order, and stops at the first failure:
#   1. merge integrity (git only)            test/jl.sh test/integrity/runtests.jl
#   2. the root test suite (every module)    test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
#   3. the documentation build (Documenter + DocumenterCitations; 0 errors required)
# Run from anywhere:   test/check_all.sh
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
run() { echo; echo "==> $*"; "$@"; }
run test/jl.sh test/integrity/runtests.jl
run test/jl.sh --project=. -e 'using Pkg; Pkg.test()'
run test/jl.sh --project=docs docs/make.jl
echo
echo "all checks passed"
