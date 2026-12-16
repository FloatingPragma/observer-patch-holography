"""Which measurement neighbourhood distinguishes a shared origin? No label in the test."""

import argparse
import json
from pathlib import Path

import numpy as np

from .assess import HASH, record
from .contact_files import receipt
from .reciprocal import rescue, slots
from .stream import HERE, PIN, ROW, digest


def public(rows, flux):
    t = rows["c"].astype(np.uint64)
    for key, h in (("b", 14), ("lags", 8), ("reports", 16)):
        t = (t << h) + rows[key]
    assert np.all(rows["b"] < 16384) and np.all(rows["c"] < 16384)
    for f in flux.T:
        assert np.all((f == -128) | (abs(f.astype(np.int32)) <= 4))
        t = (t << 4) + np.where(f == -128, 0, 5 + f.astype(np.int32)).astype(np.uint64)
    return t


def assign(labels, order, tied, n):
    # Only equality is used. An array index below is a temporary name of a class.
    left = np.zeros(len(order), bool)
    left[:-1] = tied
    mask = left.copy()
    mask[1:] |= tied
    begins = mask & np.r_[True, ~tied]
    groups = int(np.count_nonzero(begins))
    if groups:
        first = np.flatnonzero(begins)
        last = np.flatnonzero(mask & ~left)
        largest = int(np.max(last - first + 1))
        new = order[mask]
        lengths = last - first + 1
        labels[new] = np.repeat(order[first], lengths)
        witness = order[first[0] : first[0] + 2]
    else:
        new = np.empty(0, dtype=np.int32)
        largest = 1
        witness = []
    labels[order[~mask]] = order[~mask]
    return new, [n - len(new) + groups, n - len(new), largest], witness


def divide(words):
    n = len(words)
    labels = np.empty(n + 1, dtype=np.int32)
    labels[n] = -1
    order = words.argsort().astype(np.int32)
    vals = words[order]
    todo, metric, pair = assign(labels, order, vals[1:] == vals[:-1], n)
    return labels, todo, metric, pair


def refine(labels, subset, suppliers):
    old = labels[subset]
    children = labels[suppliers].T
    perm = np.lexsort((*children, old))
    tied = old[perm[1:]] == old[perm[:-1]]
    for child in children:
        tied &= child[perm[1:]] == child[perm[:-1]]
    return assign(labels, subset[perm], tied, len(labels) - 1)


def feed(index, ends, flux, src):
    raw = ends[src]
    ok = (raw < len(index)) & (flux[src, :3] != -128)
    valid = index[np.minimum(raw, len(index) - 1)]
    return np.where(ok, valid, -1)


def inspect(p, root, early=False):
    n, expected = receipt()
    meta = json.loads((root / "layout.json").read_text())
    assert meta["manifest"] == PIN and meta["source"] == HASH and digest(p) == HASH
    assert meta["raw"] == expected and digest(root / "index.i32") == meta["index"]
    for name in ("neighbors.u32", "electric.i8"):
        assert digest(root / name) == expected[name]
    index = np.memmap(root / "index.i32", dtype="<i4", mode="r")
    ends = np.memmap(root / "neighbors.u32", dtype="<u4", mode="r").reshape(n, 3)
    tape = np.memmap(root / "electric.i8", dtype="i1", mode="r").reshape(n, 8)
    data = np.memmap(p, dtype=ROW, mode="r")
    home = np.flatnonzero(index >= 0).astype(np.int32)
    assert len(home) == len(data)
    facts = np.empty(len(home), dtype=np.uint64)
    summary = []
    reverse = np.zeros(len(home), dtype=np.uint8) if early else None
    for st in range(0, len(data), 1 << 21):
        ix = slice(st, st + (1 << 21))
        assert np.array_equal(
            index[home[ix]], np.arange(st, min(st + (1 << 21), len(home)))
        )
        facts[ix] = public(data[ix], tape[home[ix], :3])
        if early:
            words = slots(home[ix], index, ends, tape)
            reverse[ix] = words[:, 0] + 4 * words[:, 1] + 16 * words[:, 2]
    example = (1363738768, 1363739233)
    test = data["k"].searchsorted(example)
    assert np.array_equal(data[test]["k"], example)
    assert facts[test[0]] >> 12 == facts[test[1]] >> 12
    print("Current signatures ready", flush=True)
    labels, todo, metric, pair = divide(facts)
    del facts
    if early:
        code = (labels[todo].astype(np.uint64) << 6) + reverse[todo]
        ix = code.argsort()
        todo, metric, pair = assign(
            labels, todo[ix], code[ix[1:]] == code[ix[:-1]], len(data)
        )
        del code, ix, reverse
    initial = [
        record(z) | {"current": tape[h, :3].tolist()}
        for z, h in zip(data[test], home[test], strict=True)
    ]
    depth = 0
    while True:
        result = {
            "round": depth,
            "counts": metric,
            "example_equal": bool(labels[test[0]] == labels[test[1]]),
            "witness": [int(data["k"][k]) for k in pair],
        }
        summary.append(result)
        print(result, flush=True)
        if not len(todo) or (depth > 0 and metric[0] == summary[-2]["counts"][0]):
            break
        children = feed(index, ends, tape, home[todo])
        todo, metric, pair = refine(labels, todo, children)
        depth += 1
    slotcheck = (
        rescue(todo, labels, index, ends, tape, home, data) if metric[-1] <= 2 else None
    )
    unresolved = []
    for k in todo[:16]:
        a = feed(index, ends, tape, home[[k]])[0]
        unresolved.append(
            [
                record(data[k]),
                tape[home[k], :3].tolist(),
                [int(data["k"][i]) if i >= 0 else None for i in a],
            ]
        )
    return {
        "manifest_sha256": PIN,
        "inputs": meta,
        "origins": len(home),
        "trace": summary,
        "early_slot": early,
        "check": slotcheck,
        "initial": initial,
        "unresolved_sample": unresolved,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--out", type=Path, default=HERE / "identity.json")
    parser.add_argument("--early-slot", action="store_true")
    a = parser.parse_args()
    if a.early_slot and a.out == HERE / "identity.json":
        a.out = HERE / "early.json"
    out = inspect(a.scratch, a.folder, a.early_slot)
    a.out.write_text(json.dumps(out, indent=2) + "\n")
