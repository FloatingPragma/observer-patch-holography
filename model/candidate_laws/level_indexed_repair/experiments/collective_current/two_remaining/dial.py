"""Bound the size of a freely running clock using unequal sector readings."""

from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "ticket_delays.py"))
clock = reader["clock"]
CONTACT = HERE.parent / "flight_clocks/contact_clocks"


def samples():
    for path, digest, entries in [
        (CONTACT / "pointer-books.json.gz",
         "0d30c415a895cdcbebc144c88bbce2b35f26cd7410e8897871ccd6754b62d634",
         [(n, 7481) for n in (0, 1, 2, 202)]),
        (HERE / "dial.json.gz",
         "f006a80936b08c91e061cca1c71e561f8ae84ccf390b894c0525cf97adffa537",
         [(202, 7482), (202, 7483)]),
    ]:
        raw = gzip.decompress(path.read_bytes())
        assert sha256(raw).hexdigest() == digest
        for row, (level, seed) in zip(json.loads(raw), entries, strict=True):
            assert row["law"] == "level_indexed_repair/0.1"
            assert row["settings"] == dict(level=level, seed=seed, stock=4, reverse_priority=False)
            yield (level, seed), {int(h): (v["near"], v["priority"], v["words"])
                                  for h, v in row["sites"].items()}


def groups(sites, model):
    """Fix only differences proved in this opening, within one endpoint type."""
    adj, nodes, _ = clock["graph"](sites)
    heights = clock["label"](adj)
    assert model in ("payers", "widths", "station")

    def state(u):
        payers = nodes[u][1]
        tag = {"payers": payers, "widths": len(payers), "station": None}
        return u[0], tag[model]

    ids = {u: i for i, u in enumerate(nodes)}
    labels = defaultdict(list)
    for u, edges in adj.items():
        for v, _, sign in edges:
            if sign == 1:
                labels[state(u), state(v)].append((ids[u], ids[v]))
    # The first listed neighbour pays 0 and receives its return.
    odd = sites[0][0][0]
    a, b, c = (odd, 1), (0, 1), (odd, 2)
    assert state(a) == state(c)
    outward = state(a), state(b)
    inward = state(b), state(c)
    assert (ids[a], ids[b]) in labels[outward]
    assert (ids[b], ids[c]) in labels[inward]
    _, events = reader["close"](labels, len(nodes), outward, inward)
    classes = defaultdict(list)
    for u, (credit, _) in nodes.items():
        if u[0] == 0:
            component, value = heights[u]
            key = component, events.root(ids[u]), state(u)
            classes[key].append((u[1], value, credit))
    return list(classes.values())


def differences(classes):
    witnesses = {}
    for points in classes:
        for i, (n, v, credit) in enumerate(points):
            for m, u, prior in points[:i]:
                assert n > m and v > u and (v - u) % 2 == 0
                if credit % 3 != prior % 3:
                    witnesses.setdefault((v - u) // 2, (m, n, prior, credit))
    return witnesses


def longest(lags):
    start = end = left = right = 0
    for lag in sorted(lags):
        if not right or lag != right + 1:
            left = lag
        right = lag
        if not start or right - left > end - start:
            start, end = left, right
    return (start, end, end - start + 2) if start else (0, 0, 1)


def report():
    for case, sites in samples():
        for model in ("payers", "widths", "station"):
            lags = differences(groups(sites, model))
            bounds = longest(lags)
            print(case, model, bounds, lags.get(bounds[0]), lags.get(bounds[1]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    report()
