"""Recover a released single from terminal occupancy frequencies only."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from ...dynamics import Sector
from ...research.free_records.box import cli
from ..slice202.complete import ROOT, PINS

# Keep the archive comparison independent of the continuing experiment.
FILES = (
    "rows.u8",
    "neighbors.u32",
    "reverse.u8",
    "electric.i8",
    "electric-summary.json",
)
WINDOW = 16
LATE = 1024
UNIT = 10**9


def acquire(root):
    directory = root / "level8"
    raw = (directory / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == PINS[8]
    meta = json.loads(raw)
    count = meta["owners"]
    assert count == meta["reporting_owners"] == 20 * 4**8
    hashes = {
        name: meta["files"]["level8/material/" + name]["sha256"] for name in FILES
    }

    def load(name):
        b = (directory / "material" / name).read_bytes()
        assert sha256(b).hexdigest() == hashes[name]
        return b

    shot = json.loads(load(FILES[4]))
    assert shot["shot"] == 0 and shot["seed"] == meta["seed"]
    r = np.frombuffer(load(FILES[0]), "u1").reshape(count, 48)
    n = np.frombuffer(load(FILES[1]), "<u4").reshape(count, 3)
    back = np.frombuffer(load(FILES[2]), "u1").reshape(count, 3)
    e = np.frombuffer(load(FILES[3]), "i1").reshape(count, 8)
    active = (r[:, 4:7] >> 4) <= 1
    for s in range(3):
        j, t = n[:, s], back[:, s]
        assert (n[j, t] == np.arange(count)).all() and (back[j, t] == s).all()
        both = (r[:, 7] >> s) & (r[j, 7] >> t) & 1
        assert np.array_equal(both, active[:, s])
    i, s = np.where(active)
    graph = csr_matrix((np.ones(len(i), "u1"), (i, n[i, s])), shape=(count, count))
    groups, component = connected_components(graph, directed=False)
    sizes = np.bincount(component)
    edges = np.bincount(component[i], minlength=groups) // 2
    trees = (sizes > 1) & (edges == sizes - 1)
    single = trees & (np.bincount(component, weights=r[:, 1]) == 1)
    occupied = np.flatnonzero(single[component] & (r[:, 1] == 1))
    assert len(occupied) == sum(single)
    census = Counter((int(sizes[component[k]]), int(e[k, 6])) for k in occupied)
    neutral, charged = [], []
    for start in occupied:
        ids = np.flatnonzero(component == component[start])
        nodes = []
        for k in ids:
            nodes.append(
                dict(
                    owner=int(k),
                    primary=r[k, :14].tolist(),
                    electric=e[k].tolist(),
                    neighbors=n[k].tolist(),
                    reverse=back[k].tolist(),
                    peer_ballot=r[n[k], 7].tolist(),
                )
            )
        (neutral if e[start, 6] == 0 else charged).append(nodes)
    return dict(
        release=meta["release"],
        seed=meta["seed"],
        shot=0,
        manifest=PINS[8],
        inputs=hashes,
        owners=count,
        components=groups,
        trees=int(sum(trees)),
        one_load=[list(k) + [v] for k, v in sorted(census.items())],
        neutral=neutral,
        charged=charged,
    )


def decode(nodes):
    """No ignored enrolled contact. Determine the stock from load and signed charge."""
    by_id = {x["owner"]: x for x in nodes}
    assert len(nodes) == len(by_id) and len(nodes) in (2, 3)
    edges = []
    for a, x in by_id.items():
        r, e = x["primary"], x["electric"]
        assert r[0] == r[1] in (0, 1) and r[3] == 255 and e[5] == e[6]
        assert e[6] in ((-3, 0, 1) if r[1] else (0,))
        assert len(set(x["neighbors"])) == 3
        for s, b in enumerate(x["neighbors"]):
            t = x["reverse"][s]
            active = (r[7] >> s) & (x["peer_ballot"][s] >> t) & 1
            assert r[4 + s] >> 4 == (0 if active else 3)
            assert e[s] == (0 if active else -128)
            if active:
                y = by_id[b]
                assert y["neighbors"][t] == a and y["reverse"][t] == s
                assert x["peer_ballot"][s] == y["primary"][7]
                priority = r[8 + 2 * s] + 256 * r[9 + 2 * s]
                assert (
                    priority > 0
                    and r[8 + 2 * s : 10 + 2 * s]
                    == y["primary"][8 + 2 * t : 10 + 2 * t]
                )
                if a < b:
                    edges.append((priority, a, b))
    assert len(edges) == len(nodes) - 1 == len({p for p, _, _ in edges})
    occupied = [a for a, x in by_id.items() if x["primary"][1]]
    assert len(occupied) == 1
    # Normalize to path order with first exchange on positions 0 and 1.
    _, a, b = sorted(edges)[0]
    path = [a, b]
    if len(edges) == 2:
        _, c, d = sorted(edges)[1]
        (middle,) = {a, b} & {c, d}
        path = [a + b - middle, middle, c + d - middle]
    return path, path.index(occupied[0])


def measured(path, start):
    """One very late block on matched trials and the first 18 calibration counts."""
    pairs = list(zip(path[:-1], path[1:], strict=True))
    s = Sector(
        pairs, {a: 4 if i == start else 0 for i, a in enumerate(path)}, [0] * len(pairs)
    )
    assert s.layers == tuple((i,) for i in range(len(pairs)))
    assert not any(s.exterior) and not s.electric.any()
    loc = [path.index(s.owners[word.index(4)]) for word in s.words]
    order = np.argsort(loc)

    def transition(count):
        return np.column_stack(
            [abs(s.evolve(count, v)) ** 2 for v in np.eye(len(path))]
        )[np.ix_(order, order)]

    p = len(pairs)
    once = transition(p)[:, start]

    def report(k):
        return [
            transition(k)[:, start],
            transition(k - p) @ once,
            transition(k + p)[:, start],
        ]

    first = []
    for k in range(WINDOW + p):
        x = transition(k)[:, start]
        v = np.rint(x * 2**k).astype(int)
        assert np.max(abs(v / 2**k - x)) < 1e-11
        first.append(v.tolist())
    late = np.array([report(k) for k in range(LATE, LATE + WINDOW)])
    return dict(initial=first, late=np.rint(UNIT * late).astype(int).tolist())


def charged_records(path, start, charge):
    """Move the input as a calibration only. Keep the archived exterior fixed."""
    n = len(path)
    p = n - 1
    label = {1: 1, -3: 5}[charge]
    s = Sector(
        list(zip(path[:-1], path[1:], strict=True)),
        {a: label if i == start else 0 for i, a in enumerate(path)},
        [0] * p,
    )
    assert s.layers == tuple((i,) for i in range(p))
    assert s.exterior[s.owners.index(path[start])] == charge
    order = np.argsort([path.index(s.owners[w.index(label)]) for w in s.words])
    u = np.stack([s.evolve(p, v) for v in np.eye(n)])[np.ix_(order, order)]
    assert np.linalg.norm(u @ u.conj().T - np.eye(n)) < 1e-11

    def report(t):
        # Input-major matrices, including the electric write of each alternative.
        return abs(np.linalg.matrix_power(u, t)) ** 2

    initial = [report(k) for k in range(9)]
    late = []
    for k in range(LATE // p, LATE // p + 8):
        free = report(k)[start]
        marked = initial[1][start] @ report(k - 1)
        older = report(k + 1)[start]
        late.append([free, marked, older])
    return dict(
        initial=np.rint(UNIT * np.array(initial)).astype(int).tolist(),
        late=np.rint(UNIT * np.array(late)).astype(int).tolist(),
    )


def read(mounted=False):
    if mounted:
        source = acquire(ROOT)
    else:
        source = json.loads(Path(__file__).with_suffix(".json").read_text())["source"]
    assert source["manifest"] == PINS[8] and source["shot"] == 0

    def charge(nodes):
        return sum(x["electric"][6] for x in nodes)

    assert all(charge(nodes) == 0 for nodes in source["neutral"])
    paths = [decode(nodes) for nodes in source["neutral"]]
    charged = {}
    for nodes in source["charged"]:
        path, start = decode(nodes)
        q = charge(nodes)
        key = f"{len(path)}:{start}:{q}"
        trial = charged_records(path, start, q)
        assert charged.setdefault(key, trial) == trial
    tally = Counter(
        (len(nodes), charge(nodes)) for nodes in source["neutral"] + source["charged"]
    )
    assert [list(k) + [v] for k, v in sorted(tally.items())] == source["one_load"]
    unique = {}
    cases = []
    for path, start in paths:
        cases.append([path, start])
        for i in range(len(path)):
            trial = measured(path, i)
            key = f"{len(path)}-{i}"
            assert unique.setdefault(key, trial) == trial
    return dict(
        source=source,
        cases=cases,
        window=WINDOW,
        late_start=LATE,
        unit=UNIT,
        late_settings=["free", "unread_after_one_sweep", "one_sweep_later"],
        profiles=unique,
        charged_profiles=charged,
    )


if __name__ == "__main__":
    cli(read, __file__)
