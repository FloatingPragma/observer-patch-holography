"""One signed-off load per address in the receiver's own first-arrival journal."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path
import numpy as np

from ....runs.read_selected import packed_blocks

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
RUN = "level202-r7904"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
INFO = RS / "particles/observer_census/information/readings.json"
RECEIPT = HERE / "arrival.npz"
WITNESS = HERE / "addresses.json"


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def metadata():
    file = RS / "runs" / RUN / "manifest.json"
    assert digest(file) == MANIFEST
    meta = json.loads(file.read_text())
    assert meta["release"] == "20261203-electric-seams-v1"
    assert not meta["closure_certified"] and meta["last_exact_version"] == 7904
    return meta


def check(tab):
    meta = metadata()
    prior = json.loads(INFO.read_text())
    assert prior["manifest_sha256"] == MANIFEST
    counts = next(c for c in prior["comparisons"] if c["id"] == "inlet")
    assert counts["y_labels"] == ["0", "1", "2", "home"]
    assert tab.shape == (7905, 4, 3) and tab.dtype == np.int64 and tab.min() >= 0
    assert tab.sum() == meta["origin_count"] == counts["n"]
    assert np.array_equal(tab.sum(axis=0).T, counts["counts"])
    assert tab[0, 3, 2] == 1 and tab[0].sum() == 1 and not tab[1:, 3].any()
    assert tab.sum(axis=(1, 2)).min() > 0


def read(root):
    meta = metadata()
    assert digest(root / RUN / "manifest.json") == MANIFEST
    journal = root / meta["journal"]
    assert digest(journal) == meta["files"][meta["journal"]]["sha256"]
    tab = np.zeros((7905, 4, 3), dtype=np.int64)
    # The first class with two different symbols, in increasing (version, inlet).
    # Keep local examples at the first 32 versions to avoid retaining the list.
    first = {}
    for offsets, versions, words in packed_blocks(journal, meta["origin_count"]):
        inlet, load = np.divmod(words, 4)
        assert versions.min() >= 0 and versions.max() <= 7904
        assert inlet.max() < 4 and load.max() < 3
        index = np.ravel_multi_index((versions, inlet, load), tab.shape)
        tab.ravel()[:] += np.bincount(index, minlength=tab.size)
        for t in np.flatnonzero(versions < 32):
            key = (int(versions[t]), int(inlet[t]))
            first.setdefault(key, {}).setdefault(int(load[t]), int(offsets[t]))
    check(tab)
    assert first[0, 3][2] == 1597151118
    v, k = min(key for key, examples in first.items() if len(examples) > 1)
    assert (v, k) == tuple(np.argwhere((tab > 0).sum(axis=2) > 1)[0])
    examples = sorted((offset, val) for val, offset in first[v, k].items())[:2]
    return tab, dict(
        manifest_sha256=MANIFEST,
        journal_sha256=digest(journal),
        version=v,
        inlet=k,
        offset_and_load=[list(pair) for pair in examples],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    t, e = read(args.root)
    if args.write:
        with RECEIPT.open("xb") as f:
            np.savez_compressed(f, arrivals=t)
        with WITNESS.open("x") as f:
            f.write(json.dumps(e, indent=2) + "\n")
    else:
        with np.load(RECEIPT) as f:
            assert np.array_equal(t, f["arrivals"])
        assert e == json.loads(WITNESS.read_text())
    print(e)
