"""Verify that two materially changed offline inputs fail the scientific tests."""

import gzip
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import check  # noqa: E402


def rejection(fn, message):
    try:
        fn()
    except ValueError as exc:
        if message in str(exc):
            return
        raise
    raise ValueError(f"Altered record passed its discriminator: {message}")


def run():
    source = gzip.decompress((HERE / "records.json.gz").read_bytes())
    data = json.loads(source)
    matrices, phases, lines = check.ingredients(data)
    _, words, _ = check.population(data, matrices, lines)
    spin, _ = check.spin_calibration(data, phases)
    # Replace the active path by the actual acquired single-axis process.
    data["tomography"]["AB-native-p1-1"] = data["tomography"]["AB-aligned-p1-1"]
    rejection(
        lambda: check.tomography(data, words, matrices),
        "independent terminal process and word law disagree",
    )
    # Supply the empirically measured native process under every half-speed label.
    # The genuine changed-law Ramsey discriminator must then disappear.
    raw = json.loads((HERE / "fringe-counts.json").read_bytes())
    for family in ("banks", "literal"):
        for key, unused in list(raw[family].items()):
            if key.endswith("-slow"):
                raw[family][key] = raw[family][key.removesuffix("-slow") + "-native"]
    with tempfile.TemporaryDirectory() as root:
        tmp = Path(root)
        shutil.copy2(HERE / "FRINGE.md", tmp)
        (tmp / "fringe-counts.json").write_text(json.dumps(raw))
        rejection(
            lambda: check.reduce_fringe(tmp, hashlib.sha256(source).hexdigest(), spin),
            "slower comparison did not falsify",
        )
    print("Both relabeled material controls were independently detected.")


if __name__ == "__main__":
    run()
