"""Join the seven v5 journals on measured origin offsets, retaining record order and all ports."""

import argparse
import json
from hashlib import file_digest
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import ranges as decoder
from model.candidate_laws.reciprocal_seam_v5.cloud.archive import (
    JOB,
    RECEIPTS,
    SLICE,
    read_verified,
)
from model.candidate_laws.reciprocal_seam_v5.cloud.records import compare_exchanges

HERE = Path(__file__).resolve().parent
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
ROOT = RECEIPTS / SLICE
PANEL = decoder.IDS
# One key, the two central ranges, five adjacent signed differences, and all seven slots plus load.
ROW = np.dtype(
    [("k", "<u4"), ("c", "<u2"), ("b", "<u2"), ("lags", "u1"), ("reports", "<u2")]
)
DEFAULT = (
    Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam v5")
    / JOB
    / "observations"
    / SLICE
    / "journals"
)


def inputs():
    run = read_verified("manifest.json", PIN, ROOT)

    def read(name):
        return read_verified(name, run["files"][SLICE + "/" + name]["sha256"], ROOT)

    histories = read("journals/histories.json")
    exchanges = read("journals/exchanges.json")
    pair, d = decoder.exchanges(exchanges)
    assert compare_exchanges(run, histories, exchanges) == pair
    assert d[0, 4] == 3728
    return pair, d, {r["receiver"]: r for r in histories["records"]}


def offsets(t):
    return [t[a] - t[b] for a, b in ((0, 1), (0, 2), (0, 3), (4, 5), (4, 6))]


def decode(a):
    b = a["lags"].astype(np.int32)
    return [(b // 3**k) % 3 - 1 for k in range(5)]


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def extract(folder, scratch):
    pair, d, records = inputs()
    streams = [decoder.history(folder, records[k], pair) for k in PANEL]
    count = 0
    prev = -1
    freq = np.zeros(243, dtype=np.int64)
    with scratch.open("xb") as fh:
        for keys, t, readings in decoder.matched(streams):
            assert (
                int(keys[0]) > prev
                and int(keys[-1]) < 2**32
                and np.all(keys[1:] > keys[:-1])
            )
            prev = int(keys[-1])
            buf = np.zeros(len(keys), ROW)
            buf["k"], buf["c"], buf["b"] = keys, t[0], t[4]
            for k, diff in enumerate(offsets(t)):
                assert np.all(abs(diff) <= 1)
                buf["lags"] += (3**k * (1 + diff)).astype(np.uint8)
            load = readings[0] % 4
            buf["reports"] = load
            for j, c in enumerate(readings):
                assert np.array_equal(load, c % 4)
                buf["reports"] |= (c.astype(np.uint16) // 4) << (2 + 2 * j)
            for diff, col in zip(decode(buf), offsets(t), strict=True):
                assert np.array_equal(diff, col)
            assert np.all(abs(t[0] - t[4]) <= d[0, 4]) and np.all(
                t[0] + t[4] >= d[0, 4]
            )
            freq += np.bincount(buf["lags"], minlength=243)
            fh.write(buf.tobytes())
            if count // 20000000 != (count + len(buf)) // 20000000:
                print("Joined", count + len(buf), flush=True)
            count += len(buf)
    assert count == int(freq.sum()) and count > 7
    return {
        "manifest_sha256": PIN,
        "rows": count,
        "scratch_sha256": digest(scratch),
        "receivers": list(PANEL),
        "lag_counts": freq.tolist(),
        "near_counts": freq.reshape(9, 27).sum(axis=0).tolist(),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scratch", type=Path)
    p.add_argument("--input", type=Path, default=DEFAULT)
    a = p.parse_args()
    print(json.dumps(extract(a.input, a.scratch), indent=2))
