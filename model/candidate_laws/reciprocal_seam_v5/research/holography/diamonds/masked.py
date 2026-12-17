"""Retrospective masked reconstruction. No receiver-to-receiver thresholds enter infer()."""

import argparse
import json
from bisect import bisect_left
from itertools import combinations
from pathlib import Path

import numpy as np

from ..receivers import assess, contact_files, stream
from .order import HERE, TARGETS, compare

MASK = (*stream.PANEL, *TARGETS)


def row(data, key):
    i = bisect_left(data["k"], key)
    assert data[i]["k"] == key
    return assess.record(data[i])


def extract(data, material):
    size, hashes = contact_files.receipt()
    for name, h in hashes.items():
        assert stream.digest(material / name) == h
    keys = np.memmap(material / "keys.u64", mode="r", dtype="<u8")
    nb = np.memmap(material / "neighbors.u32", mode="r", dtype="<u4").reshape(size, 3)
    tape = np.memmap(material / "electric.i8", mode="r", dtype="i1").reshape(size, 8)
    assert len(keys) == size
    offers = []
    for key in TARGETS:
        i = bisect_left(keys, key)
        assert keys[i] == key
        contacts = []
        for port, other in enumerate(nb[i]):
            j = int(other)
            assert j < size and int(keys[j]) not in MASK
            (reverse,) = np.flatnonzero(nb[j] == i)
            current = int(tape[i, port])
            assert int(tape[j, reverse]) == (-128 if current == -128 else -current)
            contacts.append(
                {
                    "key": int(keys[j]),
                    "serviced": current != -128,
                    "versions": row(data, int(keys[j]))["versions"],
                }
            )
        offers.append({"key": key, "contacts": contacts})
    # Every adjacent difference of encoded versions is in [-1,1].
    # The compressed counts c,b can reject a row before decoding the lags.
    shell = []
    for start in range(0, len(data), 1 << 21):
        v = data[start : start + (1 << 21)]
        for z in v[(v["c"] <= 2) | (v["b"] <= 2)]:
            if int(z["k"]) in MASK:
                continue
            r = assess.record(z)
            if min(r["versions"]) == 1:
                shell.append({"key": r["key"], "versions": r["versions"]})
    return {
        "manifest_sha256": stream.PIN,
        "joined_sha256": assess.HASH,
        "material": hashes,
        "shared_rows": len(data),
        "withheld": list(MASK),
        "external_first_shell": shell,
        "offers": offers,
    }


def infer(shell, stops):
    """Only the complete external first shell of the intersection and prefix bounds."""
    a = np.asarray([r["versions"] for r in shell], dtype=np.int64)
    assert len(a) > 0 and np.all(a.min(axis=1) == 1) and np.all(a < np.asarray(stops))
    n = len(stops)
    lo = abs(a[:, :, None] - a[:, None, :]).max(axis=0)
    assert np.all(lo + np.eye(n, dtype=int) >= 1)
    forced = set()
    # No external neighbour at i. Every two-step report there must use a
    # receiver next to the report. A unique such receiver forces that edge.
    for i in range(n):
        if np.any(a[:, i] == 1):
            continue
        for t in a[a[:, i] == 2]:
            js = np.flatnonzero(t == 1)
            if len(js) == 1:
                forced.add(tuple(sorted((i, int(js[0])))))
    possible = {(i, j) for i, j in combinations(range(n), 2) if lo[i, j] <= 1}
    if forced != possible:
        raise ValueError("undetermined receiver contacts")
    upper = (a[:, :, None] + a[:, None, :]).min(axis=0)
    np.fill_diagonal(upper, 0)
    for i, j in forced:
        upper[i, j] = upper[j, i] = 1
    for k in range(n):
        upper = np.minimum(upper, upper[:, k, None] + upper[None, k, :])
    assert np.all(upper >= lo) and np.all(upper + 1 <= np.asarray(stops))
    return {
        "forced": [list(p) for p in sorted(forced)],
        "direct": upper.tolist(),
        "underestimate_pairs": int(np.count_nonzero(np.triu(upper > lo))),
        "max_underestimate": int((upper - lo).max()),
    }


def predict(offered, all_offers=False):
    hits = [r["versions"] for r in offered if all_offers or r["serviced"]]
    assert hits and all(min(v) > 0 and len(v) == 7 for v in hits)
    return (np.min(hits, axis=0) + 1).tolist()


def restore(masked, stops):
    assert masked["withheld"] == list(MASK)
    shell = masked["external_first_shell"]
    assert len({r["key"] for r in shell}) == len(shell) and all(
        r["key"] not in MASK for r in shell
    )
    receiver = infer(shell, stops)
    offers = masked["offers"]
    assert tuple(r["key"] for r in offers) == TARGETS
    assert all(r["key"] not in MASK for x in offers for r in x["contacts"])
    # These three omitted origins cannot hide an external first neighbour.
    # One attended contact for each gives a lower bound at all stations.
    assert all(
        any(c["serviced"] and min(c["versions"]) > 2 for c in x["contacts"])
        for x in offers
    )
    homes = [predict(x["contacts"]) for x in offers]
    unfiltered = [predict(x["contacts"], True) for x in offers]
    pair = [a["versions"] for a in offers[0]["contacts"][:2] if a["serviced"]]
    assert len(pair) == 2 and np.all(abs(np.subtract(*pair)) == 2)
    mid = (np.add(*pair) // 2).tolist()
    assert mid == homes[0]
    return {
        "receiver": receiver,
        "predicted_arrivals": homes,
        "first_two_midpoints": mid,
        "ignoring_attendance": unfiltered,
    }


def check(masked, saved):
    assert masked["joined_sha256"] == saved["joined_sha256"] == assess.HASH
    assert masked["manifest_sha256"] == saved["manifest_sha256"] == stream.PIN
    result = restore(masked, saved["stops"])
    _, d, _ = stream.inputs()
    assert result["receiver"]["direct"] == d.tolist()
    truth = [r["versions"] for r in saved["source_readings"]]
    assert result["predicted_arrivals"] == truth
    diff = np.subtract(result["ignoring_attendance"], truth)
    assert np.any(diff)
    return {
        **result,
        "matched_directed": d.size - len(d),
        "matched_additional": int(diff.size),
        "unfiltered_errors": diff.tolist(),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", type=Path)
    p.add_argument("observations", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "masked.json")
    args = p.parse_args()
    path = args.stage / "v5-matched.bin"
    assert __debug__ and stream.digest(path) == assess.HASH
    data = np.memmap(path, dtype=stream.ROW, mode="r")
    masked = extract(data, args.observations / stream.SLICE / "material")
    saved = json.loads((HERE / "certificate.json").read_text())
    restore(masked, saved["stops"])
    assert compare([row(data, k) for k in TARGETS]) == {
        k: v for k, v in saved.items() if k != "spheres"
    }
    result = check(masked, saved)
    print(result)
    args.out.write_text(
        json.dumps({"inputs": masked, "check": result}, indent=2) + "\n"
    )
