#!/usr/bin/env bash
# Build repository dependencies with the pinned toolchain, then run the local proofs.
set -euo pipefail

src=$(cd "$(dirname "$0")" && pwd -P)
cd "$src/../../../../Lean"
lake build +ObserverPatchHolography.CoreAxioms:olean \
           +InformationProjection.GlobalObjective:olean \
           +EventAlgebra.OperationalBornBridge:olean

# One-pass mode loads Mathlib once. Only the imports are consolidated.
if [[ "${1:-}" == --one-pass ]]; then
    cd "$src"
    {
        sed -n '/^import /p' ReturnVoteProjection.lean Blind.lean
        for module in Meaning ReturnVoteProjection Certified Corners Blind; do
            sed '/^import /d' "$module.lean"
        done
    } | (cd ../../../../Lean && lake env lean --stdin)
    exit
fi

work=$(mktemp -d "$PWD/.lake/build/returnVote.XXXXXXXX")
trap 'rm -f -- "$work"/{ReturnVoteProjection,Certified}.olean*; rmdir -- "$work"' EXIT
lake env bash -s -- "$src" "$work" <<'CHECK'
set -euo pipefail
src=$1
work=$2
export LEAN_PATH="$work:$LEAN_PATH"
lean -R "$src" -o "$work/ReturnVoteProjection.olean" "$src/ReturnVoteProjection.lean"
lean -R "$src" -o "$work/Certified.olean" "$src/Certified.lean"
lean -R "$src" "$src/Corners.lean"
lean -R "$src" "$src/Meaning.lean"
lean -R "$src" "$src/Blind.lean"
CHECK
