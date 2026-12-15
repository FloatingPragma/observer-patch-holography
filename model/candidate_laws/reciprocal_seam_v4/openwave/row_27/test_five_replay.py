"""Rebuild the five_replay.mjs settlement comparison from the two RER deposits."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import source

EXPECTED = "033545ea2311a478f06ee833b178c2d61baf47a5e7a083fe1ad083c1556829a1"
HOLDERS = [152, 288, 291, 290, 153]


def compact(data):
    return json.dumps(data, separators=(",", ":"))


def deposited():
    spheres = (
        Path(__file__).resolve().parents[1] / "slice202/receipts/spheres/manifest.json"
    )
    index = source.RUNS / "manifest.json"
    assert (
        source.digest(spheres)
        == "07bf4fdb6f554f2e7dda0db759ac60e3cc5587fcdf5789bb064e74fe58dd92d9"
    )
    assert (
        source.digest(index)
        == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
    )
    for path in [spheres, index]:
        manifest = json.loads(path.read_bytes())
        assert manifest["release"] == "20261203-electric-seams-v1"
        (row,) = [
            r for r in manifest["runs"] if (r["level"], r["seed"]) == (2, 2026120113)
        ]
        assert (
            row["archive_sha256"]
            == "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb"
        )
    archive = source.RUNS / row["archive"]
    assert source.digest(archive) == row["archive_sha256"]
    with np.load(archive, allow_pickle=False) as data:
        assert (int(data["level"]), int(data["seed"])) == (2, 2026120113)
        raw = data["primary_rows"]
        peers = data["neighbors"][HOLDERS]
        receipts = data["first_receipts"].astype("<u2")
    assert receipts.shape == (len(raw), len(raw)) == (320, 320)
    # The player uses 11 bytes per owner, separate from the full archive hash.
    primary = np.concatenate([raw[:, :2], raw[:, 4:7], raw[:, 8:14]], axis=1)
    ranks = np.ascontiguousarray(raw[HOLDERS, 8:14]).view("<u2")
    report = dict(
        holders=HOLDERS,
        owners=len(raw),
        primary=sha256(primary.tobytes()).hexdigest(),
        journal=sha256(receipts[0].tobytes()).hexdigest(),
        all_receipts=sha256(receipts.tobytes()).hexdigest(),
        peers=peers.tolist(),
        ranks=ranks.tolist(),
        first_receipts=receipts[np.ix_(HOLDERS, HOLDERS)].tolist(),
    )
    return dict(digest=sha256(compact(report).encode()).hexdigest(), **report)


def test_five_replay():
    replay = deposited()
    assert replay["digest"] == EXPECTED
    # Check both native slots on every path contact and all packed words,
    # including the direction-dependent ingress. Transposing would fail.
    for j, (a, b) in enumerate(zip(HOLDERS, HOLDERS[1:])):
        for i, other in ((j, b), (j + 1, a)):
            slot = replay["peers"][i].index(other)
            assert replay["ranks"][i][slot] == [25, 24, 23, 4][j]
    for i, row in enumerate(replay["first_receipts"]):
        for j, word in enumerate(row):
            step = i + (j > i) - (j < i)
            slot = 3 if i == j else replay["peers"][i].index(HOLDERS[step])
            assert word == (abs(i - j) << 4) | 4 | slot
    assert replay["first_receipts"][0][-1] != replay["first_receipts"][-1][0]


if __name__ == "__main__":
    print(compact(deposited()))
