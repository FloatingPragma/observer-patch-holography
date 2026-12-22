"""Export the actual pulse differences and sign receipts with a complete custody check."""

from pathlib import Path
import sys
import json
import numpy as np
from ...chime import sphere
from ..one_write import ordinary, read
from ..ring_scale import pack, settle

HERE = Path(__file__).parent
LIMIT = 53
A, B = 397, 440
digest = pack.s.digest


def export(root, dest):
    manifest = settle.ORIGINAL / "large.json"
    if digest(manifest) != digest(root / "manifest.json"):
        raise ValueError("wrong opening")
    row = json.loads(manifest.read_bytes())["cases"][settle.KEY]
    sample = ordinary.load(root, settle.KEY, row)
    info, tape, sign, sa = read.delivered(sample, A)
    other, meter, alt, sb = read.delivered(sample, B)
    if (
        info != other
        or sa["active_sha256"] != sb["active_sha256"]
        or sa["active_sha256"] != row["seals"][0]["active_sha256"]
    ):
        raise ValueError("different receipts")
    for key in tape:
        np.testing.assert_array_equal(tape[key], meter[key])
    np.testing.assert_array_equal(sign, alt)
    w = (
        sphere._codes(info)
        .reshape(len(info["faces"]), -1, 3)[:, :LIMIT]
        .transpose(1, 0, 2)
    )
    data = dict(
        words=w,
        labels=tape["lab"][:LIMIT],
        delta=tape["lo"][:LIMIT] - tape["hi"][:LIMIT],
        sign=sign[:LIMIT],
    )
    chart = json.loads((pack.VIEW / "chart.json").read_bytes())
    if any(info[k] != v for k, v in chart.items()):
        raise ValueError("wrong chart")
    with np.load(pack.HERE / "prior.npz") as prior:
        np.testing.assert_array_equal(prior["ballots"], info["ballots"])
        np.testing.assert_array_equal(prior["lo"] - prior["hi"], data["delta"][0])
    base = pack.load()["original"]
    for key, field in (("words", "words"), ("labels", "lab"), ("sign", "sign")):
        np.testing.assert_array_equal(data[key][-2:], base[field][:2])
    dest.mkdir(exist_ok=False, parents=True)
    path = dest / "records.npz"
    np.savez_compressed(path, **data)
    meta = dict(
        receivers=[sa, sb],
        manifest=digest(manifest),
        history=row["files"],
        delivery=digest(path),
        prior=digest(pack.HERE / "prior.npz"),
        chart=digest(pack.VIEW / "chart.json"),
        plan=digest(HERE / "PLAN.md"),
    )
    (dest / "source.json").write_text(json.dumps(meta, indent=1) + "\n")


def load():
    meta = json.loads((HERE / "source.json").read_text())
    for k, p in (
        ("delivery", HERE / "records.npz"),
        ("prior", pack.HERE / "prior.npz"),
        ("chart", pack.VIEW / "chart.json"),
        ("manifest", settle.ORIGINAL / "large.json"),
        ("plan", HERE / "PLAN.md"),
    ):
        if meta[k] != digest(p):
            raise ValueError("changed " + k)
    info = json.loads((pack.VIEW / "chart.json").read_bytes())
    with np.load(pack.HERE / "prior.npz") as prior:
        info["ballots"] = prior["ballots"].tolist()
        gain = prior["gain"][:LIMIT]
    with np.load(HERE / "records.npz") as z:
        data = dict(z)
    return info, data, gain


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
