#!/usr/bin/env bash
# Run from any directory. Lake selects the repository toolchain and dependencies.
set -euo pipefail

src=$(cd "$(dirname "$0")" && pwd -P)
cd "$src/../../../../Lean"
lake build +ObserverPatchHolography.CoreAxioms:olean +InformationProjection.GlobalObjective:olean

work=$(mktemp -d "$PWD/.lake/build/rays.XXXXXXXX")
trap 'rm -f -- "$work"/RaysProjection.olean*; rmdir -- "$work"' EXIT
lake env bash -s -- "$src" "$work" <<'CHECK'
set -euo pipefail
src=$1
work=$2
export LEAN_PATH="$work:$LEAN_PATH"
lean -R "$src" "$src/Meaning.lean"
lean -R "$src" -o "$work/RaysProjection.olean" "$src/RaysProjection.lean"
lean -R "$src" "$src/Stopped.lean"
lean -R "$src" "$src/Middle.lean"
CHECK
