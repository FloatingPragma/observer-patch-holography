"""Run the released sharp instrument on the fixed Level 202 ballots and bookings."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "coupled/electric_run.cpp"
RELEASE = "20261203-electric-seams-v1"
RUN = "level202-r7904"
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
ARCHIVE = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
    / RELEASE
    / "observations"
)
FILES = (
    "keys.u64",
    "neighbors.u32",
    "reverse.u8",
    "core-mask.u8",
    "ports.u8",
    "rows.u8",
    "electric.i8",
    "geometry.json",
    "boundary.json",
    "electric-summary.json",
)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(p):
    h = sha256()
    with p.open("rb") as f:
        while data := f.read(2**22):
            h.update(data)
    return h.hexdigest()


def check(archive, folder):
    path = archive / RUN / "manifest.json"
    require(digest(path) == PIN, "Different acquisition")
    m = json.loads(path.read_bytes())
    require(m["electric_kernel_sha256"] == digest(SOURCE), "Electric source changed")
    for name in FILES:
        require(
            digest(folder / name) == m["files"][RUN + "/material/" + name]["sha256"],
            "Bad file " + name,
        )
    require(
        json.loads((folder / "boundary.json").read_bytes())["core_certified"],
        "Uncertified",
    )
    return m


def inputs(p):
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    p.add_argument(
        "--material", type=Path, help="Optional byte-identical material directory"
    )
    p.add_argument("--scratch", type=Path, required=True)
    p.add_argument("--verify", action="store_true")


def record(path, obj, verify):
    raw = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if verify:
        require(path.read_text() == raw, "Different receipt " + path.name)
    else:
        path.write_text(raw)


def replay(archive, material, work, verify):
    m = check(archive, material)
    spec = json.loads((material / "electric-summary.json").read_bytes())
    require(spec["shot"] == 0 and spec["seed"] == m["seed"], "Unexpected shot")
    work.mkdir(parents=True, exist_ok=True)
    results = {}
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        exe = Path(tmp) / "electric"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", SOURCE, "-o", exe]
            + ([] if sys.platform == "darwin" else ["-lcrypto"]),
            check=True,
        )
        charges = Path(tmp) / "charges"
        charges.write_bytes(bytes(x % 256 for x in spec["charge_thirds"]))
        for shot in range(3):
            path = Path(tmp) / f"shot-{shot}.i8"
            cmd = [
                exe,
                material,
                str(m["owners"]),
                material / "keys.u64",
                str(m["seed"]),
                str(shot),
                charges,
                path,
            ]
            counts = json.loads(subprocess.check_output(cmd))
            checksum = digest(path)
            if shot == 0:
                require(
                    checksum == m["electric_sha256"] and counts == spec["counts"],
                    "Replay differs",
                )
            else:
                dest = work / path.name
                if dest.exists():
                    require(digest(dest) == checksum, "Different file in scratch")
                else:
                    path.rename(dest)
            results[str(shot)] = dict(sha256=checksum, including_buffer=counts)
            print("shot", shot, checksum, flush=True)
    record(
        HERE / "replay.json",
        dict(
            run=RUN,
            release=RELEASE,
            manifest_sha256=PIN,
            kernel_sha256=m["electric_kernel_sha256"],
            seed=m["seed"],
            shots=results,
        ),
        verify,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    inputs(p)
    args = p.parse_args()
    replay(
        args.archive,
        args.material or args.archive / RUN / "material",
        args.scratch,
        args.verify,
    )
