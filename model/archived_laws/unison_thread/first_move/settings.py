"""Pre-contact selection and readouts. No next-write visits or winners are used."""

import json
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ...unison.candidate import appointments
from ..compass import archive, late, second
from ..radial import project
from ..ranging import packet

HERE = Path(__file__).parent
VIEW = HERE / "view"
PLAN = "dbbd6cdae2caf319db8515de9c4729277da0e5f23597f05475207787efadd587"
FIRST = late.FIRST


def pins():
    if archive.digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("different comparison")
    return dict(
        plan=PLAN,
        archive=archive.digest(archive.ROOT / "manifest.json"),
        contacts=archive.digest(packet.VIEW / "hashes.json"),
        restriction=archive.digest(second.ROOT / "hashes.json"),
    )


def isolated(loads, neighbors, order):
    """Upper bound on possible foreign arrivals at each of A's three peers."""
    roots = np.flatnonzero(loads != 1).tolist()
    busy = set(roots)
    mark = [0] * len(loads)
    for h in roots:
        for peer in neighbors[h]:
            mark[peer] |= 1 << h
    # All initially single-single contacts have equal score. Thread uses
    # stable ballot order. Incoming contamination can spread along that order.
    for a, b in order:
        if a not in busy and b not in busy:
            mark[a] = mark[b] = mark[a] | mark[b]
    return [
        h
        for h in roots
        if mark[h] == 0 and all(mark[j] == 1 << h for j in neighbors[h])
    ]


def select(info, loads):
    order = appointments(info)[1]
    for t, row in enumerate(loads, FIRST):
        for h in isolated(row, info["neighbors"], order):
            yield t, h, int(row[h]) - 1


def gradient(info, alternative):
    vectors, eigen, pairs, _, _, dims, _, _ = project.frame(info, check=alternative)
    if dims[0] != 3:
        raise ValueError("wrong angular multiplicity")
    a, b = pairs.T
    g = (vectors[a, :3] - vectors[b, :3]) / np.sqrt(eigen[:3])
    return pairs, g


def settings(info, tape, alternative=False):
    n = len(info["faces"])
    codes = sphere._codes(info).reshape(n, -1, 3)
    # Index 0 is close FIRST. The final close has no successor.
    loads = codes[:, FIRST - 1 : -1, 2].T.astype(int) // 3 % 3
    close = tape["close"][FIRST - 1 : -1]
    rows = np.asarray(list(select(info, loads)), dtype=int)
    t, h, q = rows.T
    k = t - FIRST
    peers = np.asarray(info["neighbors"])[h]
    pairs, g = gradient(info, alternative)
    a, b = pairs.T
    edge = np.full((n, n), -1, int)
    edge[a, b] = edge[b, a] = np.arange(len(a))
    slots = edge[np.arange(n)[:, None], info["neighbors"]]
    if (slots < 0).any():
        raise ValueError("unidentified edge")
    equal = loads[:, a] == loads[:, b]
    incident = slots[h]
    if equal[k[:, None], incident].any() or not np.all(loads[k[:, None], peers] == 1):
        raise ValueError("not an isolated origin")
    signed = np.where(h[:, None] < peers, 1, -1) * close[k[:, None], incident]
    if not np.all(np.diff(np.sort(signed), axis=1) > 0):
        raise ValueError("tied incident priority")

    if alternative:
        # Independent frame, rank-revealing least squares, no normal equations.
        coord = np.stack(
            [
                np.linalg.lstsq(g[mask], y[mask], rcond=None)[0]
                for mask, y in zip(equal, close, strict=True)
            ]
        )
        whitened = None
    else:
        gram = np.einsum("se,ei,ej->sij", equal, g, g, optimize=True)
        rhs = np.where(equal, close, 0.0) @ g
        coord = np.linalg.solve(gram, rhs[:, :, None])[:, :, 0]
        val, v = np.linalg.eigh(gram)
        if val.min() <= 1e-6:
            raise ValueError("no measured projection")
        invroot = (v / np.sqrt(val[:, None, :])) @ v.transpose(0, 2, 1)
        whitened = np.einsum("ti,tij->tj", rhs, invroot)
    field = coord @ g.T
    source = (field[k[:, None, None], slots[peers]] ** 2).sum(2) * n / 24
    return dict(rows=rows, closing=signed, source=source), whitened


def export(root, dest):
    meta = pins()
    dest.mkdir(parents=True, exist_ok=False)
    hashes = json.loads((second.ROOT / "hashes.json").read_bytes())["files"]
    files = {}
    for key in packet.keys():
        name = key + ".npz"
        if archive.digest(second.ROOT / name) != hashes[key]:
            raise ValueError("changed prior projection")
        first, other = late.deliveries(key, root)
        if first[0] != other[0]:
            raise ValueError("different journals")
        original, projection = settings(*first)
        check, _ = settings(*other, alternative=True)
        np.testing.assert_array_equal(original["rows"], check["rows"])
        np.testing.assert_array_equal(original["closing"], check["closing"])
        np.testing.assert_allclose(
            original["source"], check["source"], rtol=0, atol=1e-8
        )
        np.testing.assert_array_equal(
            np.argsort(original["source"]), np.argsort(check["source"])
        )
        with np.load(second.ROOT / name) as observed:
            np.testing.assert_allclose(projection, observed["first"], rtol=0, atol=1e-9)
        f = dest / name
        np.savez_compressed(f, **original)
        err = float(np.max(abs(original["source"] - check["source"])))
        files[name] = dict(digest=archive.digest(f), max_source_difference=err)
        print(key, len(original["rows"]), err, flush=True)
        del first, other
    (dest / "hashes.json").write_text(
        json.dumps(dict(**meta, files=files), indent=1) + "\n"
    )


def load(key, view=VIEW):
    meta = json.loads((view / "hashes.json").read_bytes())
    files = meta.pop("files")
    name = key + ".npz"
    if meta != pins() or files[name]["digest"] != archive.digest(view / name):
        raise ValueError("changed predictors")
    with np.load(view / name) as f:
        return dict(f)


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
