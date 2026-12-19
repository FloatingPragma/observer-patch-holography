"""One-lag response to fresh assignments without evolving any link in the reader."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from ..reunion_stock import read as source

HERE = Path(__file__).parent
CUT = np.log(200 * 64 / 0.01)
BASE = 1.2 * (np.sin(1 / 18) + np.sin(1 / 12))
STAKE = np.array([0.004, 0.012, 0.036, 0.108, 0.324])


def geometry(mesh):
    corners = [[] for _ in mesh.pair]
    rings = {}
    doors = {}
    for nodes, edges, revs in mesh.rings:
        for node, loop, flip in zip(nodes, edges, revs, strict=True):
            rings[int(node)] = {
                int(f): -1 if rev else 1 for f, rev in zip(loop, flip, strict=True)
            }
            for f in loop:
                corners[f].append(int(node))
    for edge in np.flatnonzero((mesh.slot == 2).all(1)).tolist():
        seen = 0
        near = 0
        listeners = []
        for j in corners[edge]:
            seen |= 1 << j
            for f in rings[j]:
                for k in corners[f]:
                    near |= 1 << k
            outer = []
            for f, c in rings[j].items():
                if f == edge:
                    continue
                remote = set(mesh.pair[edge]).isdisjoint(mesh.pair[f])
                outer.append((f, c, remote))
            assert sum(e[2] for e in outer) == len(outer) - 2
            listeners.append((j, rings[j][edge], outer))
        if len(listeners) != 2:
            raise ValueError("bad incident corners")
        doors[edge] = (seen, near, listeners)
    return doors


def launches(mesh, book):
    doors = geometry(mesh)
    edges = np.array(list(doors), int)
    active = book[1:-1, edges, :2].sum(2) % 2 == 1
    t, e, listen = [], [], []
    for step, row in enumerate(active, start=1):
        blocked = 0
        for edge in edges[row]:
            seen, near, area = doors[edge]
            if not seen & blocked:
                blocked |= near
                t.append(step)
                e.append(int(edge))
                listen.append(area)
    return np.asarray(t, int), np.asarray(e, int), listen


def monitors(mesh, book):
    t, e, listen = launches(mesh, book)
    count = len(t)
    nodes = np.empty((count, 2), int)
    orient = np.empty_like(nodes)
    receivers = np.zeros((count, 2, 5), int)
    directed = np.zeros_like(receivers)
    remote = np.zeros_like(receivers)
    for idx, area in enumerate(listen):
        for k, (j, sign, outer) in enumerate(area):
            nodes[idx, k] = j
            orient[idx, k] = sign
            for i, (f, c, far) in enumerate(outer):
                receivers[idx, k, i] = f
                directed[idx, k, i] = c
                if far:
                    remote[idx, k, i] = c
    assert np.unique(t[:, None] * mesh.corners + nodes).size == 2 * count
    mask = directed != 0
    assert (
        np.unique((t[:, None, None] * len(mesh.pair) + receivers)[mask]).size
        == mask.sum()
    )
    return t, e, nodes, orient, receivers, directed, remote


def measure(info, tape):
    mesh = source.reader.layout(info)
    book = source.words(info, mesh)
    t, e, nodes, o, f, all_edges, outer = monitors(mesh, book)
    r = t + 1
    sign = book[t, e, 2] - book[t, e, 3]
    assert (abs(sign) == 1).all()
    np.testing.assert_array_equal(sign, np.sign(tape["lo"][t, e] - tape["hi"][t, e]))
    rates = tape["rate"]

    def loop(step):
        a, b, c, d = rates[step[:, None], nodes].transpose(2, 0, 1)
        return (
            (0.4 * b - 0.6 * d),
            b,
            -d,
            0.4 * np.tan(1 / 18) * a + 0.6 * np.tan(1 / 12) * c,
        )

    prev = loop(t)[0]
    z, trip, doub, price = loop(r)

    def pair(arr):
        return (arr * o).mean(1)

    # On these listeners the allocation being tested has no direct current.
    # Following transfers at the receiving edge are subtracted exactly.
    mean = (tape["lo"][r[:, None, None], f] + tape["hi"][r[:, None, None], f]) / 2
    before = (mean + tape["close"][t[:, None, None], f]) / 2
    change = book[r[:, None, None], f, 2] - book[r[:, None, None], f, 0]
    force = 3 * (before + change - tape["close"][r[:, None, None], f])
    weight = 6 / (1 + (all_edges != 0).sum(2))

    def project(observed, c):
        return pair((observed * c).sum(2) / (weight * (c != 0).sum(2)))

    return dict(
        label=r + 1,
        edge=e,
        sign=sign,
        loop=pair(z),
        triplet=pair(trip),
        doublet=pair(doub),
        earlier=pair(prev),
        electric=project(force, all_edges),
        remote=project(force, outer),
        prior=project(tape["close"][t[:, None, None], f] - mean, outer),
        real=price.mean(1),
    )


def evidence(y):
    """Log factors against a residual with conditionally symmetric sign."""
    x = y[:, None] * STAKE
    return (x - np.logaddexp(x, -x) + np.log(2)).sum(0).tolist()


def score(data):
    s = data["sign"]
    n = len(s)
    report = dict(n=n, plus=int((s > 0).sum()), real=float(data["real"].sum()))
    for name in (
        "loop",
        "triplet",
        "doublet",
        "earlier",
        "electric",
        "remote",
        "prior",
    ):
        y = s * data[name]
        limit = {"triplet": 3 * np.sin(1 / 18), "doublet": 2 * np.sin(1 / 12)}.get(
            name, BASE
        )
        row = dict(
            value=float(y.sum()),
            square=float(y @ y),
            arrival=evidence(y),
            reverse=evidence(-y),
        )
        if name not in ("earlier", "prior"):
            row["unit"] = evidence(limit - y)
        if name in ("loop", "electric", "remote"):
            residual = y - data["real"]
            row.update(above=evidence(residual), below=evidence(-residual))
        report[name] = row
    return report


def cases(data):
    t = data["label"]
    panels = {
        "all": t > 0,
        "3-8": t <= 8,
        "9-24": (t > 8) & (t <= 24),
        "25-64": (t > 24) & (t <= 64),
        "65+": t > 64,
    }
    return {
        k: score({q: z[mask] for q, z in data.items()}) for k, mask in panels.items()
    }


def display(row):
    n = row["n"]
    if n == 0:
        return dict(n=0)
    report = dict(n=n, plus=row["plus"], real=row["real"] / n)
    for k, c in row.items():
        if not isinstance(c, dict):
            continue
        avg = c["value"] / n
        z = dict(mean=avg, scatter=float(np.sqrt(max(0, c["square"] / n - avg**2) / n)))
        for label, v in c.items():
            if isinstance(v, list):
                z[label] = float(logsumexp(v) - np.log(len(STAKE)))
        report[k] = z
    return report


def one(job):
    pin, info, tape = source.extract(job)
    data = measure(info, tape)
    return job[1], pin, cases(data)


def run(data, extra, large):
    prior = json.loads((source.HERE / "read.json").read_bytes())["cases"]
    pins, entries = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for key, pin, row in pool.map(one, source.jobs(data, extra, large)):
            if key in entries:
                raise ValueError("duplicate booking")
            if pin is not None:
                pins[key] = pin, None
            entries[key] = row
            print(key, row["all"]["n"], flush=True)
    source.replication.combine(pins, lambda z: len(z))
    if entries.keys() != prior.keys() or len(entries) != 180:
        raise ValueError("missing bookings")
    panels = {
        level: {
            k: display(v)
            for k, v in source.total(
                [v for key, v in entries.items() if key.startswith(level)]
            ).items()
        }
        for level in ("L2", "L3")
    }
    checks = {k: display(v["all"]) for k, v in entries.items()}
    return dict(cut=CUT, unit=BASE, panels=panels, cases=checks)


if __name__ == "__main__":
    result = run(**vars(source.parser().parse_args()))
    (HERE / "impulse.json").write_text(
        json.dumps(result, allow_nan=False).replace('}, "L', '},\n"L') + "\n"
    )
