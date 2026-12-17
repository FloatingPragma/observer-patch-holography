"""Extract the shared opening records of every site in the v5 comparisons."""

import json
from bisect import bisect_left
from hashlib import sha256
from pathlib import Path

import numpy as np

from ...research.holography.receivers import assess, glue, stream

HERE = Path(__file__).resolve().parent


def sites():
    central = json.loads((stream.HERE / "central.json").read_bytes())
    assert central["manifest_sha256"] == stream.PIN
    keys = {r["key"] for r, _ in central["report"]}
    homes = json.loads((HERE.parent / "row_04/panel.json").read_bytes())["homes"]
    guide = json.loads((HERE.parent / "baryons/guide.json").read_bytes())["records"]
    return sorted(keys | set(map(int, homes)) | {entry["key"] for entry in guide})


def extract(folder=stream.DEFAULT.parent):
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == stream.PIN
    joined = np.memmap(
        folder.parents[1] / "receiver-analysis" / "v5-matched.bin", stream.ROW, "r"
    )
    rows = []
    for name in sites():
        i = bisect_left(joined["k"], name)
        assert joined[i]["k"] == name
        rows.append([name, i, joined[i].tobytes().hex()])
    return {"manifest": stream.PIN, "joined": assess.HASH, "rows": rows}


def tables():
    frozen = json.loads((HERE / "origins.json").read_bytes())
    assert frozen["manifest"] == stream.PIN and frozen["joined"] == assess.HASH
    assert (
        sha256((stream.ROOT / "manifest.json").read_bytes()).hexdigest() == stream.PIN
    )
    v = np.frombuffer(b"".join(bytes.fromhex(x[2]) for x in frozen["rows"]), stream.ROW)
    assert v["k"].tolist() == [x[0] for x in frozen["rows"]] == sites()
    homes = {int(x["k"]): assess.record(x) for x in v}
    args = (
        v["c"].astype(np.int32),
        v["b"].astype(np.int32),
        [(1 + i) // 2 for i in stream.decode(v)[:3]],
        glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    points = glue.chart(*args)
    wide = glue.wide(points, *args, 1674)
    alternate = glue.ORIGINS.copy()
    alternate[4:, 2] -= 1670
    return homes, ((points.T, glue.ORIGINS), (wide.T, alternate))


if __name__ == "__main__":
    print(json.dumps(extract(), indent=2))
