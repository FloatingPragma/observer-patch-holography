# Replaying the native electric-seam release

The Atlas observation directory contains `sources.json`, the SHA-256 of the downloadable scientific source bundle, and a separate manifest for each run. Each run manifest identifies the native geometry, material rows, sharp electric records and journal that observers compared. The Level 202 radius-3000 face-field trajectory has its own preparation receipt and 3,001 indexed cuts.

Unpack the source bundle into a directory containing `rer/`, `oph-model-sim/` and `deps/`. From `rer/`, use Python 3.11 with NumPy 2.3.5, SciPy, SymPy and a C++17 compiler. The sharp electric reader uses the OpenSSL development library on Linux. `coupled/tables.bin.gz` contains the exact detector calibration. Its decompressed SHA-256 is `7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a`.

## Small complete spheres

From `rer/`, run the following command. The four NPZ files contain acquired native material and electric rows and the measured first-arrival journals for every receiver.

```sh
python -B -m model.candidate_laws.reciprocal_seam.runs.replay generate --output ./settled-small --levels 1 2 3 4
```

## Complete Level 13 sphere

Place the Level 13 `geometry.json`, `neighbors.u32`, `reverse.u8` and `ports.u8` from the manifest in an otherwise empty `./level13-material/` directory. These files specify all 1,342,177,280 owner addresses and the native mouths of their reciprocal seams. The runner checks the three geometry SHA-256 digests before using them. Put temporary output on a volume with space for the complete sphere.

```sh
python -B -m model.candidate_laws.reciprocal_seam.large_native_primary ./level13-material --level 13 --seed 2026120113
python -B -m model.candidate_laws.reciprocal_seam.complete_journal ./level13-material --owner 0 --output ./level13-journal
```

Compare the enrolled-component census, raw origins, measured supplier route, material rows and sharp electric bytes with the independent digests in the run manifest. Wall-clock and memory measurements describe the host used for that execution.

## Buffered Level 202 cuts

For a registered Level 202 run, download its `geometry.json`, `neighbors.u32`, `reverse.u8`, `ports.u8`, `keys.u64` and `core-mask.u8` into `./slice/`. The seed is 2026120202. The keys are native address offsets relative to the chart base in `geometry.json`. Both the reported core and the certification halo participate in material preparation. Only the certified core contributes to the reporting denominator.

```sh
law=model/candidate_laws/reciprocal_seam
owners=$(python -c 'import json; print(json.load(open("slice/geometry.json"))["owners"])')
gzip -dc "$law/coupled/tables.bin.gz" > ./tables.bin
c++ -O3 -std=c++17 "$law/coupled/coupled_run.cpp" -o ./material
./material --geometry ./slice --owners "$owners" --seed 2026120202 --keys ./slice/keys.u64 --core ./slice/core-mask.u8 --tables ./tables.bin --rows ./slice/rows.u8 --summary ./slice/summary.json
python -B -m model.candidate_laws.reciprocal_seam.electric_archive ./slice --seed 2026120202
```

To replay the selected receiver from those authenticated rows, run the following in the same directory and compare the raw-origin hash and supplier witnesses with the published receipt.

```sh
python -B - <<'PY'
from pathlib import Path
from model.candidate_laws.reciprocal_seam import RELEASE, level202_observer
folder = Path("slice")
hashes = {name: level202_observer.file_hash(folder / name) for name in level202_observer.HASHES}
level202_observer.replay(folder, Path("selected-journal"), input_hashes=hashes, release=RELEASE, base_release=RELEASE)
PY
```

To reconstruct the independently clocked face experiment on the radius-3000 material, run the command below.

```sh
python -B -m model.candidate_laws.reciprocal_seam.face_history ./slice ./face-field --ticks 3000
```

The supplemental run's pre-execution sizing record and execution receipt identify its radius, halo, address, native source fingerprints and six timed stages. The exact 1152-bit angular topology compiler is included under `model/experiments/mamenas_visser_formation/lss202_geometry/`. The supplied `deps/cloud/geometry/topology-protocol.json` binds the geometric coordinate convention. The AWS checkpoint hashes listed in `sources.json` identify the actual producer and independent-control invocations. Archived observational baselines were used for cross-checking. Current observational data can be downloaded from the run manifests.
