"""Which static clock ratios fit the shared first-arrival records alone?"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..row_28.expansion import MANIFEST, PANEL_SHA
from ..slice202 import ranges as r

C, B = r.IDS[0], r.IDS[4]
PANEL = Path(r.__file__).with_suffix(".json")
FILE = Path(__file__).with_suffix(".json")


def pairs(first, second):
    # Match the two sorted certified streams irrespective of other receivers.
    buf = [next(first), next(second)]
    while all(v is not None for v in buf):
        end = min(k[-1] for k, _, _ in buf)
        parts = []
        for i, values in enumerate(buf):
            k = values[0]
            n = len(k) if k[-1] == end else k.searchsorted(end, side="right")
            parts.append(tuple(v[:n] for v in values))
            buf[i] = tuple(v[n:] for v in values)
        (x, t, m), (y, u, n) = parts
        if len(x) and len(y):
            j = np.minimum(x.searchsorted(y), len(x) - 1)
            cover = x[j] == y
            k = j[cover]
            r.require((m[k] % 4) == (n[cover] % 4), "load disagreement")
            yield y[cover], t[k], u[cover], m[k], n[cover]
        for i, stream in enumerate((first, second)):
            if not len(buf[i][0]):
                buf[i] = next(stream, None)
    for stream in (first, second):
        for _ in stream:
            pass


def scan(path, panel):
    r.require(r.digest(path / "level202-r13952/manifest.json") == MANIFEST, "manifest")
    folder = path / "journals"
    head = folder / "histories.json"
    r.require(r.digest(head) == panel["histories_sha256"], "header")
    header = json.loads(head.read_bytes())
    records = {i["receiver"]: i for i in header["records"]}
    ex = folder / "exchanges.json"
    r.require(
        r.digest(ex) == panel["exchanges_sha256"] == header["exchanges_sha256"],
        "home records",
    )
    home, ds = r.exchanges(json.loads(ex.read_bytes()))
    assert ds.tolist() == panel["direct_records"]
    assert records[C]["journal_sha256"] == panel["central"]["journal_file_sha256"]
    # For each B count preserve both extreme C counts and an actual witness.
    count = 0
    length = 1 + records[B]["productive_ticks"]
    minimum = np.full(length, 10**6, dtype=np.int64)
    maximum = np.zeros(length, dtype=np.int64)
    rows = np.zeros((2, length, 5), dtype="<i8")
    for keys, a, b, s, t in pairs(
        *(r.history(folder, records[i], home) for i in (C, B))
    ):
        external = (keys != C) & (keys != B)
        assert np.all((a[external] > 0) & (b[external] > 0))
        count += int(external.sum())
        for side, agg, op in [(0, minimum, np.minimum), (1, maximum, np.maximum)]:
            op.at(agg, b[external], a[external])
            idx = np.flatnonzero(external & (agg[b] == a))
            rows[side, b[idx]] = np.stack(
                [keys[idx], a[idx], b[idx], s[idx], t[idx]], axis=1
            )
    # If several origins tie, the last written one suffices.
    assert np.all(rows[0, 1:, 1] == minimum[1:]) and np.all(rows[1, :, 1] == maximum)
    assert np.all(maximum[1:] > 0)
    return dict(
        count=count,
        bins=length - 1,
        bounds_digest=sha256(
            np.column_stack((minimum[1:], maximum[1:])).astype("<i8").tobytes()
        ).hexdigest(),
        witnesses=select(rows, int(ds[0, 4])),
    )


def select(rows, d):
    high = max(rows[1, 1:], key=lambda z: F(int(z[1]) - 1 - d, int(z[2])))
    low = min(rows[0, d + 2 :], key=lambda z: F(int(z[1]), int(z[2]) - 1 - d))
    return [high.tolist(), low.tolist()]


def inverse(alpha, q=F(1)):
    t = (q / alpha) ** 2
    return (t - 1) / (t - F(1, 2))


def survey(h, d):
    # One compatible scale in C proper tick units under equal proper durations.
    alpha = sqrt((1 - h) / (1 - h / 2))
    length = d * (1 + alpha) / 2
    radius = length / (sqrt(1 - h) * (1 + h * log((2 - h) / (1 - h))))
    return dict(
        h=h,
        alpha=alpha,
        offset=d * (1 - alpha) / 2,
        range=length,
        radius=radius,
        mass_length=h * radius / 2,
    )


def read(path=None):
    assert r.digest(PANEL) == PANEL_SHA
    panel = json.loads(PANEL.read_bytes())
    d = panel["direct_records"][0][4]
    assert d == panel["direct_records"][4][0] == 3728
    source = scan(path, panel) if path else json.loads(FILE.read_bytes())["common"]
    (_, a, b, _, _), (_, p, q, _, _) = source["witnesses"]
    lo = F(a - 1 - d, b)
    hi = F(p, q - 1 - d)
    assert 0 < lo < 1 < hi
    limit = inverse(lo)
    return dict(
        manifest_sha256=MANIFEST,
        panel_sha256=PANEL_SHA,
        receivers=[C, B],
        home=d,
        common=source,
        alpha_open=[str(lo), str(hi)],
        compactness_limit=str(limit),
        examples=[survey(x, d) for x in (0.0, float(limit) / 2)],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observations", type=Path)
    print(json.dumps(read(parser.parse_args().observations), indent=2, allow_nan=False))
