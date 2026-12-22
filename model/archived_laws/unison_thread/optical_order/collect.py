"""Extract first possible active closes in the delivered contact order."""

from pathlib import Path
import json
import sys

import numpy as np

from ..compass import archive, late
from ..radial import order, queue_check

HERE = Path(__file__).parent
VIEW = HERE / "view"
HOMES = (0, 1279, 639)


def backward(info, lab):
    """Propagate earliest reachable target closes through reverse contact layers."""
    t, n, _ = lab.shape
    pairs, layers = order.links(info, lab)
    values = np.full((n, 3), t + 1, dtype="<i4")
    table = np.empty((3, 3, t), dtype="<i4")
    for i in range(t - 1, -1, -1):
        values[HOMES, np.arange(3)] = i + 1
        table[:, :, i] = values[list(HOMES)]
        for step in reversed(layers[i]):
            a, b = pairs[step].T
            values[a] = values[b] = np.minimum(values[a], values[b])
    return table


def forward(lab):
    """Propagate latest source ancestors with a queue, then invert each list."""
    t, n, _ = lab.shape
    last = [[0] * n for _ in HOMES]
    seen = np.empty((3, 3, t), dtype="<i4")
    for i, contacts in enumerate(lab):
        rows = contacts.tolist()
        queue_check.advance(rows, last[0], last[1])
        queue_check.advance(rows, last[2], last[2])
        for source, (h, labels) in enumerate(zip(HOMES, last, strict=True)):
            labels[h] = i + 1
            seen[source, :, i] = [labels[k] for k in HOMES]
    if (np.diff(seen) < 0).any():
        raise ValueError("lost an ancestor")
    first = np.empty_like(seen)
    for edge in np.ndindex(3, 3):
        first[edge] = 1 + np.searchsorted(seen[edge], np.arange(1, t + 1))
    return first


def validate(table, writes):
    if table.shape != (3, 3, writes) or table.dtype != np.dtype("<i4"):
        raise ValueError("incomplete table")
    labels = np.arange(1, writes + 1)
    if np.any(np.diff(table) < 0) or np.any(table > writes + 1):
        raise ValueError("invalid order")
    for i, j in np.ndindex(3, 3):
        if i == j:
            np.testing.assert_array_equal(table[i, j], labels)
        elif (table[i, j] <= labels).any():
            raise ValueError("inter-home same or earlier close")


def pin():
    digest = archive.digest(archive.ROOT / "manifest.json")
    if (
        digest
        != json.loads((archive.ROOT / "hashes.json").read_bytes())["manifest.json"]
    ):
        raise ValueError("unexpected settlement manifest")
    return dict(
        manifest=digest,
        plan=archive.digest(HERE / "PLAN.md"),
        homes=list(HOMES),
        receivers=[0, 1279],
    )


def starts():
    return {k: v["writes"] for k, v in archive.cases().items() if k.startswith("L3-")}


def export(root, dest):
    meta = pin()
    if archive.digest(root / "manifest.json") != meta["manifest"]:
        raise ValueError("different run")
    dest.mkdir(parents=True, exist_ok=False)
    files = {}
    for key, writes in starts().items():
        (info, left), (other, right) = late.deliveries(key, root)
        if info != other:
            raise ValueError("different receiver histories")
        np.testing.assert_array_equal(left["lab"], right["lab"], strict=True)
        table = backward(info, left["lab"])
        validate(table, writes)
        np.testing.assert_array_equal(table, forward(right["lab"]), strict=True)
        path = dest / (key + ".npy")
        np.save(path, table, allow_pickle=False)
        files[path.name] = archive.digest(path)
        print(key, writes, flush=True)
        del left, right
    (dest / "hashes.json").write_text(
        json.dumps(dict(**meta, files=files), indent=1) + "\n"
    )


def read(view=VIEW):
    meta = json.loads((view / "hashes.json").read_bytes())
    files = meta.pop("files")
    if meta != pin() or list(files) != [k + ".npy" for k in starts()]:
        raise ValueError("wrong plan, stations or starts")
    for key, writes in starts().items():
        path = view / (key + ".npy")
        if archive.digest(path) != files[path.name]:
            raise ValueError("changed opportunities")
        table = np.load(path, allow_pickle=False)
        validate(table, writes)
        yield key, table


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
