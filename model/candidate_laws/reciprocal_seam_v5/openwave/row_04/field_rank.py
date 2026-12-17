"""Opening-plane census and one controlled nonplanar v5 vacancy trial."""

import argparse
import json
from bisect import bisect_left
from hashlib import sha256
from itertools import pairwise
from pathlib import Path

import numpy as np

from ... import dynamics
from ..world.records import glue, stream
from . import field_sites as sites

FILE = Path(__file__).with_suffix(".json")
PLANE = (0, -3724, -1670, -5394)


def stratum(v):
    z = stream.decode(v)
    mask = sum(((z[i] + 1) // 2) << i for i in range(3))
    s = glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3)
    assert np.array_equal(s, 1 + z[3] + (z[4] + 1) // 2)
    bucket = (v["c"] >= 2056).astype(int) + (v["c"] >= 3726)
    return 1000 * mask + 100 * s + 10 * bucket + (v["b"] <= 1)


def trial(data, colour=1, copied=False):
    """Hold the two exterior contacts after the sharp shot. Count complete lists."""
    homes = data["vacancy_path"]
    rows = {
        v[0]: (bytes.fromhex(h), e, peers)
        for _, v, _, h, e, peers in data["exceptions"]
    }
    edges = list(pairwise(homes))
    labels = dict(zip(homes, (5, 4, colour, 0), strict=True))
    for n, label in labels.items():
        raw, e, _ = rows[n]
        assert (raw[1], e[6]) == (int(label != 0), dynamics.Q[label])
    flux = []
    for (x, y), order in zip(edges, (15, 20, 28), strict=True):
        for a, b in ((x, y), (y, x)):
            raw, e, peers = rows[a]
            j = [p[0] for p in peers].index(b)
            assert int.from_bytes(raw[8 + 2 * j : 10 + 2 * j], "little") == order
            if a == x:
                flux.append(e[j])
            else:
                assert e[j] == -flux[-1]
    assert flux == [0, 0, 1]
    s = dynamics.Sector(edges, labels, flux)
    assert s.layers == ((0,), (1,), (2,))
    vacancy = np.array(
        [[word[s.owners.index(n)] == 0 for n in homes] for word in s.words]
    )
    if copied:
        from scipy.linalg import expm

        p = abs(s.launch()) ** 2
        turns = [abs(expm(-1j * s._generator(layer))) ** 2 for layer in s.layers]
        out = [p @ vacancy]
        for _ in range(3):
            for u in turns:
                p = u @ p
            out.append(p @ vacancy)
        return np.array(out)
    return np.array([abs(s.evolve(3 * j)) ** 2 @ vacancy for j in range(4)])


def public(data, ldc):
    """Compare all displayed lifts and the three compact field lists."""
    folder = ldc / "docs/LSS/data/reciprocal_seam_v5/world"
    assert stream.digest(folder / "sky.json") == data["sky_sha256"]
    sky = json.loads((folder / "sky.json").read_bytes())
    assert sky["shared"] == data["join"] and sky["manifest"] == data["manifest"]
    rows = sky["rows"]
    t = np.array([r[2] for r in rows]).T
    ports = np.array([r[3] for r in rows]).T
    r, b = t[0], t[4]
    args = (
        r,
        b,
        [(r - t[j] + 1) // 2 for j in (1, 2, 3)],
        glue.signs(ports[4], ports[6]),
    )
    x = glue.chart(*args)
    wide = glue.wide(x, *args, 1674)
    assert np.array_equal(np.vstack((x, wide[2])).T, [a[4] for a in rows])
    assert len(rows) == 9340
    for name, digest, n, exceptions in data["published_fields"]:
        path = folder / "fields" / name
        assert stream.digest(path) == digest
        u = np.loadtxt(path, dtype=int, delimiter=",", skiprows=1)
        residue = u[:, 2:6] - u[:, 6, None] * [1, 2, 1, 2]
        assert len(u) == n and u[(residue != PLANE).any(axis=1)].tolist() == exceptions


def archive(data, folder, join, isolated):
    """One optional sequential join pass and indexed reads for the 13 exceptions."""
    assert stream.digest(folder / "manifest.json") == data["manifest"]
    assert stream.digest(isolated) == data["isolated_sha256"]
    idx = np.load(isolated)
    assert np.all(np.diff(idx) > 0)
    count = np.zeros((2, 7400), dtype=np.int64)
    digest = sha256()
    pos = 0
    with join.open("rb") as source:
        while raw := source.read((1 << 20) * stream.ROW.itemsize):
            digest.update(raw)
            v = np.frombuffer(raw, stream.ROW)
            k = stratum(v)
            sub = idx[slice(*idx.searchsorted([pos, pos + len(v)]))] - pos
            count[0] += np.bincount(k, minlength=7400)
            count[1] += np.bincount(k[sub], minlength=7400)
            pos += len(v)
    assert digest.hexdigest() == data["join"]
    assert [[k, *count[:, k]] for k in np.flatnonzero(count[0])] == data["census"]

    def table(name, dtype, width):
        return np.memmap(folder / "material" / name, dtype, "r").reshape(-1, width)

    keys = table("keys.u64", "<u8", 1)[:, 0]
    peers = table("neighbors.u32", "<u4", 3)
    words = table("rows.u8", "u1", 48)
    electric = table("electric.i8", "i1", 8)
    v = np.memmap(join, stream.ROW, "r")
    for j, opening, i, h, e, nb in data["exceptions"]:
        assert list(v[j].tolist()) == opening and idx[idx.searchsorted(j)] == j
        assert keys[i] == opening[0] and words[i, :14].tobytes().hex() == h
        assert electric[i].tolist() == e
        for o, (n, k, single, load) in zip(peers[i], nb, strict=True):
            assert keys[o] == n and words[o, 1] == load and bisect_left(v["k"], n) == k
            u = idx.searchsorted(k)
            assert (
                bool(k < len(v) and v[k]["k"] == n and u < len(idx) and idx[u] == k)
                == single
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--join", type=Path, default=sites.JOIN)
    parser.add_argument("--isolated", type=Path)
    args = parser.parse_args()
    data = json.loads(FILE.read_bytes())
    if args.ldc:
        public(data, args.ldc)
    if args.archive:
        if not args.isolated:
            parser.error("--archive needs --isolated")
        archive(data, args.archive, args.join, args.isolated)
    print(json.dumps(trial(data).tolist()))
