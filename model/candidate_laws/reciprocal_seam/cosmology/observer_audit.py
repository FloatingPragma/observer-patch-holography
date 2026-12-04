"""Check release ancestry and run the standalone observer archive audit."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path
import subprocess


FILES = (
    "material/geometry.json",
    "material/keys.u64",
    "material/neighbors.u32",
    "material/reverse.u8",
    "material/core-mask.u8",
    "material/rows.u8",
    "material/electric.i8",
)
RELEASE = "20261203-electric-seams-v1"
RUNS = {
    "level202-r2582": "51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}
KERNELS = {
    "native_kernel_sha256": "18e3153e4cdb4ee1e436a6807e6e43aa17cc34e5f7e7bee6fe30abab2518ebc1",
    "electric_kernel_sha256": "de9c49ec42ac42407e5ae7b99769b1100e94c415451c8d6a29e5190f2e3c27e5",
}


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("observations", type=Path)
    parser.add_argument("run", choices=RUNS)
    args = parser.parse_args()
    archive, run = args.observations, args.run
    path = archive / run / "manifest.json"
    actual_digest = digest(path)
    if actual_digest != RUNS[run]:
        raise ValueError(f"Different run manifest: {actual_digest}")
    manifest = json.loads(path.read_text())
    if (manifest["release"] != RELEASE
            or any(manifest[field] != kernel for field, kernel in KERNELS.items())):
        raise ValueError("Different native or electric producer")
    print(f"{run} release {RELEASE} manifest SHA-256 {actual_digest}", flush=True)
    for name in [f"{run}/{f}" for f in FILES] + [f"api/{run}/version-entries.bin"]:
        pin = manifest["files"][name]
        path = archive / name
        if path.stat().st_size != pin["bytes"] or digest(path) != pin["sha256"]:
            raise ValueError(f"Archive input failed verification: {name}")
    geometry = json.loads((archive / run / "material" / "geometry.json").read_text())
    subprocess.run([
        str(args.executable.resolve()), str(archive), run, str(geometry["owners"]),
        str(geometry["center_index"]), str(geometry["core_radius"]), str(manifest["origin_count"]),
    ], check=True)


if __name__ == "__main__":
    main()
