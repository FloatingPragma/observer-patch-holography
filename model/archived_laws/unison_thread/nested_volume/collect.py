"""Anchor bounds on all received active closes, with two independent sweeps."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ..compass import archive, late
from ..radial import order, queue_check

HERE = Path(__file__).parent
VIEW = HERE / "view"
HOMES = (0, 1279)


def sweep(info, lab, queued):
    """Build the final histogram only after finding both bounds of each event."""
    T, n, _ = lab.shape
    data = np.empty((2, T, n, 2), dtype="<i4")
    if not queued:
        pairs, layers = order.links(info, lab)
    for k in (0, 1):
        init = -T - 1 if k else 0
        if queued:
            x, y = [init] * n, [init] * n
        else:
            levels = np.full((n, 2), init, dtype="<i4")
        for j in range(T - 1, -1, -1) if k else range(T):
            label = -(j + 1) if k else j + 1
            step = j + 1 if k else j
            if 0 < step < T:
                if queued:
                    visits = lab[step, :, ::-1] if k else lab[step]
                    queue_check.advance(visits.tolist(), x, y)
                else:
                    groups = layers[step]
                    for layer in reversed(groups) if k else groups:
                        a, b = pairs[layer].T
                        levels[a] = levels[b] = np.maximum(levels[a], levels[b])
            if queued:
                x[HOMES[0]] = y[HOMES[1]] = label
                data[k, j, :, 0] = x
                data[k, j, :, 1] = y
            else:
                levels[HOMES, np.arange(2)] = label
                data[k, j] = levels
    data[1] *= -1
    i = np.arange(1, T + 1)[:, None, None]
    if (np.diff(data, axis=1) < 0).any() or (data[0] > i).any() or (data[1] < i).any():
        raise ValueError("invalid access bounds")
    return data


def histogram(bounds):
    _, t, n, _ = bounds.shape
    result = []
    for k in (0, 1):
        p, f = bounds[:, :, :, k]
        valid = (p >= 1) & (f <= t)
        key = (p[valid] - 1) * t + f[valid] - 1
        table = np.bincount(key, minlength=t * t).reshape(t, t)
        if table.sum() > n * t or not np.all(np.diag(table) == 1):
            raise ValueError("incorrect active population")
        result.append(table)
    return np.array(result, dtype="<i4")


def shells(info):
    links = np.asarray(info["neighbors"])
    n = len(links)
    d = np.zeros((n, n))
    d[np.arange(n)[:, None], links] = 1
    if np.trace(d) or (d.sum(1) != 3).any() or (d.T != d).any():
        raise ValueError("previous version peers must be three reciprocal neighbours")
    hops = shortest_path(d, directed=False, indices=list(HOMES), unweighted=True)
    # Independent expansion by previous-version references.
    for row, h in zip(hops, HOMES, strict=True):
        active = np.zeros(n, bool)
        active[h] = True
        for i in range(int(row.max()) + 1):
            np.testing.assert_array_equal(active, row <= i)
            active |= active[links].any(1)
    return np.array(
        [np.bincount(r.astype(int), minlength=int(hops.max()) + 1) for r in hops],
        dtype="<i4",
    )


def support(info, data):
    """Follow-up. Compare the two directions across a single active step."""
    t = np.arange(22, data.shape[1])
    rows = []
    for k, home in enumerate(HOMES):
        out = data[0, t, :, k] >= t[:, None]
        back = data[1, t - 1, :, k] <= t[:, None] + 1
        peers = [home, *info["neighbors"][home]]
        if not (out & back)[:, peers].all():
            raise ValueError("missing direct opportunities")
        either = out ^ back
        ij = np.argwhere(either)
        witness = [-1, -1, -1]
        if len(ij):
            i, j = ij[0]
            witness = [t[i], j, int(out[i, j])]
        rows.append(
            [
                len(t),
                either.any(1).sum(),
                (out & ~back).sum(),
                (back & ~out).sum(),
                *witness,
            ]
        )
    return np.array(rows, dtype="<i4")


def pin():
    return dict(
        plan=archive.digest(HERE / "PLAN.md"),
        homes=list(HOMES),
        manifest=archive.digest(archive.ROOT / "manifest.json"),
        groups=archive.digest(archive.HERE / "late.json"),
    )


def export(root, dest):
    if archive.digest(root / "manifest.json") != pin()["manifest"]:
        raise ValueError("different archive")
    dest.mkdir(parents=True, exist_ok=False)
    files = {}
    for key, row in archive.cases().items():
        if not key.startswith("L3-"):
            continue
        left, right = late.deliveries(key, root)
        first, lab = left[0], left[1]["lab"]
        if first != right[0] or row["writes"] != len(lab):
            raise ValueError("different receiver histories")
        np.testing.assert_array_equal(lab, right[1]["lab"], strict=True)
        data = sweep(first, lab, False)
        np.testing.assert_array_equal(
            data, sweep(right[0], right[1]["lab"], True), strict=True
        )
        path = dest / (key + ".npz")
        np.savez_compressed(
            path,
            histogram=histogram(data),
            shells=shells(first),
            support=support(first, data),
        )
        files[path.name] = archive.digest(path)
        print(key, len(lab), flush=True)
        del left, right, data
    (dest / "hashes.json").write_text(
        json.dumps(dict(**pin(), files=files), indent=1) + "\n"
    )


def inputs(view=VIEW):
    manifest = json.loads((view / "hashes.json").read_bytes())
    files = manifest.pop("files")
    keys = [k for k in archive.cases() if k.startswith("L3-")]
    if manifest != pin() or list(files) != [k + ".npz" for k in keys]:
        raise ValueError("different selections or commitments")
    groups = json.loads((archive.HERE / "late.json").read_bytes())["starts"]
    for key in keys:
        path = view / (key + ".npz")
        if archive.digest(path) != files[path.name]:
            raise ValueError("changed histogram")
        with np.load(path) as packet:
            hist, shell, one = packet["histogram"], packet["shells"], packet["support"]
        t = groups[key]["last"] + 1
        if (
            hist.shape != (2, t, t)
            or np.any(hist < 0)
            or np.tril(hist, -1).any()
            or not np.all(shell.sum(1) == 1280)
        ):
            raise ValueError("invalid count tables")
        yield key, hist, shell, groups[key], one


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
