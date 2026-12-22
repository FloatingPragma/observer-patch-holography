"""Project native raw simulated detector arrays and the SPARC catalogues for offline replay."""

import argparse
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OPEN = HERE.parents[1]
RER = next(p for p in HERE.parents if (p / "Lean/lean-toolchain").is_file())
NATIVE = OPEN / "gravity_geometry/native_signal"
SKY = OPEN / "gravity_geometry/row19_overlap/astronomical_identification"


def read(path):
    return json.loads(path.read_bytes())


def extract():
    cap = read(NATIVE / "cap-meter.json")
    arms = {}
    for label, meta, archive, names in (
        (
            "spectral",
            "local_calibrations.json",
            "local_calibrations.npz",
            [f"calibrated_cap_{i}" for i in range(4, 10)],
        ),
        (
            "original",
            "long_acquisition.json",
            "long_records.npz",
            [f"c0_cap_{i}" for i in range(4)] + ["c0_mixture_8", "c0_mixture_9"],
        ),
    ):
        room = read(NATIVE / meta)["rooms"][0]
        count = len(room["cell_ids"])
        rows = []
        with np.load(NATIVE / archive) as raw:
            for name in names:
                records = raw[name]
                clock = records[:, 2:].reshape(-1, 8, count)
                fired = clock[:, 0, room["receiver"]] <= 256
                # Four pure line-pair preparations, followed by low and high mixture.
                rows.append([int(sum(fired)), len(fired) - int(sum(fired))])
        arms[label] = rows
    midpoint = {}
    with np.load(NATIVE / "independent-probe.npz") as raw:
        for name in raw.files:
            midpoint[name] = [
                [
                    [int(t), int(n)]
                    for t, n in sorted(Counter(raw[name][:, col]).items())
                ]
                for col in (2, 3)
            ]
    hist = read(SKY / "product-caps.json")
    mark = read(SKY / "mark-control.json")
    table = RER / "code/cosmology/rar_deep_regime/data"
    rings = defaultdict(list)
    for ln in (table / "table2.dat").read_text().splitlines():
        fields = ln.split()
        rings[fields[0]].append(list(map(float, fields[2:8])))
    galaxies = {}
    for ln in (table / "table1.dat").read_text().splitlines():
        f = ln.split()
        galaxies[f[0]] = dict(
            d=float(f[2]),
            ed=float(f[3]),
            i=float(f[5]),
            ei=float(f[6]),
            lum=float(f[7]),
            rd=float(f[11]),
            hi=float(f[13]),
            rhi=float(f[14]),
            quality=int(f[17]),
            rings=rings[f[0]],
        )
    cap_inputs = {
        k: cap[k]
        for k in ("seam", "trials_per_bank", "reference_and_held_joint_counts")
    }
    cap_inputs["clocks"] = [
        {k: r[k] for k in ("phase_counts", "uniform_attempts", "rejected_minus")}
        for r in cap["local_clocks"]
    ]
    inputs = dict(
        cap=cap_inputs,
        terminal_hit_miss=arms,
        midpoint_time_histograms=midpoint,
        independent_products=[
            {"seed": lab["seed"], "histograms": lab["raw_histograms"]}
            for lab in hist["laboratories"]
        ],
        changed_mark={
            k: [a["counts_positive_negative"] for a in v["arms"]]
            for k, v in mark["gates"].items()
        },
        lens_weights=read(SKY / "lens-weights.json")["rows"],
        effective_stacks={
            k: [
                [v["effective_logmass"], v["observed"], v["quoted_error"]] for v in vals
            ]
            for k, vals in read(SKY / "matched-lensing.json").items()
        },
    )
    raw = json.dumps(galaxies, separators=(",", ":")).encode()
    return {
        "inputs.json": (json.dumps(inputs, separators=(",", ":")) + "\n").encode(),
        "inputs-sparc.json.gz": raw,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    write = cli.parse_args().write
    for name, blob in extract().items():
        target = HERE / name
        if write:
            target.write_bytes(
                gzip.compress(blob, mtime=0) if name.endswith(".gz") else blob
            )
        stored = target.read_bytes()
        if (gzip.decompress(stored) if name.endswith(".gz") else stored) != blob:
            raise SystemExit(f"Projection mismatch in {name}")
        print(name, hashlib.sha256(stored).hexdigest())
