#!/usr/bin/env bash
# Check the candidate proofs in the repository's pinned Lean environment.
set -euo pipefail

src=$(cd "$(dirname "$0")" && pwd -P)
cd "$src/../../../../Lean"
lake build +ObserverPatchHolography.CoreAxioms:olean \
           +EventAlgebra.OperationalBornBridge:olean
for module in Cell DenseRecords; do
    lake env lean "$src/$module.lean"
done
