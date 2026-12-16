"""Small reproducible extract of the two matched 210-stop face records."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

OUT = Path(__file__).with_suffix(".json")
SIGNAL = "a68fe59588b1f49bca86951d493f7b395245746ac4fcdb3cbff07bf746b35599"
RAIL = "955b80896fcce3fae101a4484d2a89b6788e2ac0f6865585b939691db586dbac"
RUNS = {
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r13952": "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def extract(root, rail):
    source = root / "acquisition.json"
    info = json.loads(source.read_text())
    contacts = json.loads(rail.read_text())
    if digest(rail) != RAIL or contacts["manifest_sha256"] != RUNS["level202-r3000"]:
        raise ValueError("wrong rail record")
    record, other = info["sources"]
    for name in ("owners", "priority", "indices", "apertures", "areas"):
        if record[name] != other[name]:
            raise ValueError(name)
    for src, (name, pin), file in zip(
        info["sources"], RUNS.items(), ("small.npy", "large.npy"), strict=True
    ):
        if (src["run"], src["manifest"], src["seed"], src["shot"], src["release"]) != (
            name,
            pin,
            2026120202,
            0,
            "20261203-electric-seams-v1",
        ) or digest(root / file) != SIGNAL:
            raise ValueError("face run mismatch")
    owners = record["owners"]
    if set(owners) != {1597151118, *contacts["guide"]} or owners[0] != 1597151118:
        raise ValueError("unmatched observers")
    key = dict(zip("GABCDEHJKLF", contacts["guide"], strict=True))
    data = np.load(root / "small.npy", allow_pickle=False)
    if data.shape != (210, 15, 15) or not np.allclose(
        data, data.swapaxes(1, 2), rtol=0, atol=1e-13
    ):
        raise ValueError("invalid face response")
    sums = {
        str(z): sum(mat * z**j for j, mat in enumerate(data)).tolist()
        for z in (0.5, 0.75)
    }
    return dict(
        runs=RUNS,
        release=record["release"],
        seed=record["seed"],
        shot=0,
        acquisition_sha256=digest(source),
        both_signals_sha256=SIGNAL,
        rail_sha256=RAIL,
        homes=key,
        receiver=owners[0],
        faces={k: record["indices"][owners.index(v)] for k, v in key.items()},
        areas=record["areas"],
        apertures=record["apertures"],
        first_four=data[:4].tolist(),
        sums=sums,
    )


def transform(z):
    return np.array(json.loads(OUT.read_text())["sums"][str(z)])


if __name__ == "__main__":
    if len(sys.argv) == 3:
        replay = extract(Path(sys.argv[1]), Path(sys.argv[2]))
        if OUT.exists():
            if replay != json.loads(OUT.read_text()):
                raise ValueError("extract differs from receipt")
            print("Both acquisitions agree with the extract.")
        else:
            OUT.write_text(json.dumps(replay, indent=1, allow_nan=False) + "\n")
    else:
        print(
            "Supply the acquisition directory and rail_signals.json to verify the extract."
        )
