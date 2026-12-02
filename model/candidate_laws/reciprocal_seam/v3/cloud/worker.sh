#!/usr/bin/env bash
# Run from the extracted v3 worker bundle. Bootstrap supplies a dedicated scratch volume.
set -euo pipefail
root=$PWD
export PYTHONPATH="$root"
candidate=model/candidate_laws/reciprocal_seam
phase() { printf '%s\n' "$1" > "$RS_CONTROL_DIR/phase.txt"; }
mkdir -p "$RS_WORK/inputs"
cp deps/cloud/geometry/topology-protocol.json "$RS_WORK/inputs/"
phase "loading native geometry inputs"
aws s3 cp --only-show-errors s3://oph-lss202-484819296236-us-east-1/runs/20261130-interval-echo-10m-1000sweep-e4d9a8/full.topology.npz "$RS_WORK/inputs/L202.npz"
echo "f0e754d1f4c3df90ae2750b4a8e5779cf1e02cfe42a2edabe2ab71186b458e39  $RS_WORK/inputs/L202.npz" | sha256sum --check -
phase "level 202 radius 3000 material and journal"
python deps/cloud/geometry/geometry_driver.py --work "$RS_WORK" --only slice --core-radius 3000 --halo 96
g++ -std=c++17 -O3 deps/boundary/closure_check.cpp -o "$RS_WORK/closure_check"
g++ -std=c++17 -O3 "$candidate/coupled/coupled_run.cpp" -o "$RS_WORK/material"
slice="$RS_WORK/l202"
"$RS_WORK/closure_check" "$slice" 2026120202 3 > "$slice/boundary.json"
owners=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["owners"])' "$slice/geometry.json")
"$RS_WORK/material" --geometry "$slice" --owners "$owners" --seed 2026120202 --keys "$slice/keys.u64" --core "$slice/core-mask.u8" --tables deps/producer/tables.bin --rows "$slice/rows.u8" --summary "$slice/summary.json"
python -m model.candidate_laws.reciprocal_seam.v3.cloud.expanded_slice "$slice" "$candidate/v3/runs/level202-central.json" "$RS_WORK/results/level202"
python "$candidate/v3/cloud/archive.py" level202 "$RS_WORK/results/level202" "$slice"
phase "level 13 complete native geometry"
aws s3 cp --only-show-errors s3://oph-lss202-484819296236-us-east-1/runs/mamenas-visser-formation-20261129/L13.gates "$RS_WORK/inputs/L13.gates"
echo "fc9303d5488b34aea2faf88ecaf02db0797c3b40474e468b4cccb4b1bf1f8e07  $RS_WORK/inputs/L13.gates" | sha256sum --check -
python deps/cloud/geometry/geometry_driver.py --work "$RS_WORK" --only full --level 13
full="$RS_WORK/l13"
python - "$full" <<'PY'
import sys, json, hashlib
from pathlib import Path
d = Path(sys.argv[1])
p = d / "geometry.json"
info = json.loads(p.read_text())
assert info["geometry_digest"] == "fc9303d5488b34aea2faf88ecaf02db0797c3b40474e468b4cccb4b1bf1f8e07" and info["owners"] == 1342177280
info["geometry_sha256"] = {}
for name in ("neighbors.u32", "ports.u8", "reverse.u8"):
    with (d/name).open("rb") as f:
        info["geometry_sha256"][name] = hashlib.file_digest(f, "sha256").hexdigest()
p.write_text(json.dumps(info, indent=2)+"\n")
PY
phase "level 13 native material preparation"
python -m model.candidate_laws.reciprocal_seam.v3.large_native_primary "$full" --level 13 --seed 2026120113 --table deps/producer/tables.bin
phase "level 13 complete observer 0 journal and component census"
python -m model.candidate_laws.reciprocal_seam.v3.complete_journal "$full" --owner 0 --output "$RS_WORK/results/level13"
phase "level 13 two direct journal comparisons across the sphere"
g++ -std=c++17 -O3 "$candidate/v3/early_versions.cpp" -o "$RS_WORK/two"
"$RS_WORK/two" "$full" 1342177280 0 "$RS_WORK/results/level13/observer0-prefix.txt" > "$RS_WORK/results/level13/all-observers-prefix.json"
python "$candidate/v3/cloud/archive.py" level13 "$RS_WORK/results/level13" "$full"
phase "both certified datasets archived"
