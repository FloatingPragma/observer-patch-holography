"""Earliest vacancy reports with every preceding eligible contact present."""

import argparse
import json
from cmath import exp
from collections import defaultdict
from functools import cache
from pathlib import Path

import numpy as np

from ... import dynamics
from ..world import frames
from . import panel

FILE = Path(__file__).with_suffix(".json")
BASE = 1565594000
SENSORS = (284, 273, 275, 274)
# Bounded material and join windows. Includes the outer cycle and second vacancy.
WINDOW = (
    273,
    274,
    275,
    276,
    277,
    279,
    282,
    284,
    285,
    286,
    287,
    293,
    296,
    298,
    299,
    301,
)
STOPS = ((2, 2, 2, 1), (3, 4, 3, 1), (5, 5, 4, 2))


def extract(folder, join):
    """Read 16 indexed homes and the endpoint loads of their incident gateways."""
    assert panel.stream.digest(folder / "manifest.json") == panel.stream.PIN

    def table(name, dtype, width):
        return np.memmap(folder / "material" / name, dtype, "r").reshape(-1, width)

    ids = table("keys.u64", "<u8", 1)[:, 0]
    rows = table("rows.u8", "u1", 48)
    peers = table("neighbors.u32", "<u4", 3)
    links = table("electric.i8", "i1", 8)
    v = np.memmap(join, panel.stream.ROW, "r")
    homes = {}
    for n in WINDOW:
        i, j = 173884583 + n - 273, 93575092 + n - 273
        assert ids[i] == BASE + n == v[j]["k"]
        homes[str(n)] = {
            "index": i,
            "joined": [j, v[j].tobytes().hex()],
            "row": rows[i, :14].tobytes().hex(),
            "electric": links[i].tolist(),
            "neighbours": [[int(ids[p]) - BASE, int(rows[p, 1])] for p in peers[i]],
        }
    return {
        "manifest": panel.stream.PIN,
        "join": panel.assess.HASH,
        "base": BASE,
        "homes": homes,
    }


def read():
    data = json.loads(FILE.read_bytes())
    assert (
        data["manifest"]
        == panel.stream.PIN
        == panel.stream.digest(panel.stream.ROOT / "manifest.json")
    )
    assert data["join"] == panel.assess.HASH and data["base"] == BASE
    homes = {int(n): r for n, r in data["homes"].items()}
    assert tuple(homes) == WINDOW
    active, charge = {}, {}
    for n, r in homes.items():
        raw = bytes.fromhex(r["row"])
        e = r["electric"]
        assert sum(f for f in e[:3] if f != -128) == e[6] - e[5]
        if raw[1] == 2:
            continue
        charge[n] = e[6] if raw[1] else None
        active[n] = {}
        for (peer, load), rank, f in zip(
            r["neighbours"], panel.ranks(raw), e[:3], strict=True
        ):
            if peer in homes:
                assert load == bytes.fromhex(homes[peer]["row"])[1]
            assert bool(rank) == (f != -128)
            if rank and load < 2:
                active[n][peer] = (rank, f)
    for n, links in active.items():
        for peer, (rank, f) in links.items():
            if peer in homes:
                assert active[peer][n] == (rank, -f)
    return homes, active, charge


def past(active, stops):
    """Recurse on the two local predecessors of each demanded contact."""
    events = set()

    def include(home, count):
        if not count:
            return
        order = sorted((r, peer) for peer, (r, _) in active[home].items())
        period, slot = divmod(count - 1, len(order))
        r, other = order[slot]
        event = (period + 1, r, min(home, other), max(home, other))
        if event in events:
            return
        events.add(event)
        include(home, count - 1)
        remote = active[other]
        include(other, period * len(remote) + sum(t < r for t, _ in remote.values()))

    for n, stop in zip(SENSORS, stops, strict=True):
        include(n, stop)
    return sorted(events)


def geometry(homes):
    """All 28 World views from the compact receiver rows."""
    raw = b"".join(bytes.fromhex(r["joined"][1]) for r in homes.values())
    v = np.frombuffer(raw, panel.stream.ROW)
    assert v["k"].tolist() == [BASE + n for n in homes]
    for u, r in zip(v, homes.values(), strict=True):
        assert u["reports"] & 3 == bytes.fromhex(r["row"])[0]
    counts = np.array([panel.assess.record(w)["versions"] for w in v])
    args = (
        v["c"].astype(int),
        v["b"].astype(int),
        [(1 + d) // 2 for d in panel.stream.decode(v)[:3]],
        frames.glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    x = frames.glue.chart(*args)
    for wide, points in enumerate((x, frames.glue.wide(x, *args, 1674))):
        anchors = frames.glue.ORIGINS.copy()
        if wide:
            anchors[4:, 2] -= 1670
        assert np.array_equal(abs(points.T[:, None] - anchors).max(axis=2), counts)
        for axis in (1, 2):
            for k, anchor in enumerate(anchors):
                rel = points.T - anchor
                xyz = frames.coordinates(rel, axis)
                assert np.array_equal(
                    frames.recover(xyz, counts[:, k], k < 4, axis), rel
                )
                yield xyz[[list(homes).index(n) for n in SENSORS]]


def transfer(lib):
    """Guaranteed first-hit probabilities and determinant. Accept interval math."""
    g = lib.pi / 4
    value = 1
    out = []
    for n in (15, 33, 57):
        w = lib.sqrt((46656 * g * g + n * n) / 46656)
        value *= (g * lib.sin(w) / w) ** 2
        out.append(value)
    return out


@cache
def turn(left, right, e):
    """One native comparison. The unobserved tape is fixed on a sharp launch."""
    return dynamics.release({((left, right), (e,), ()): 1}, [(0, 1)], 1)


def example(active, charge):
    """One finite-tree calibration. Colour 1 for every positive single."""
    edges = [(a, b) for t, _, a, b in past(active, STOPS[-1]) if t == 1]
    names = sorted({n for e in edges for n in e})
    fields = [active[a][b][1] for a, b in edges]
    # The native schedule depends only on the ordered edges.
    layers = dynamics.Sector(edges, dict.fromkeys(names, 4), fields).layers
    labels = {None: 0, 0: 4, 1: 1, -3: 5}
    word = tuple(labels[charge[n]] for n in names)
    state = {(word, tuple(fields)): 1}
    counts = dict.fromkeys(names, 0)
    out = []
    for group in layers * 3:
        idle = set(range(len(edges))) - set(group)
        state = {
            (w, f): z * exp(-1j * sum(f[j] ** 2 for j in idle) / 108)
            for (w, f), z in state.items()
        }
        for k in group:
            a, b = edges[k]
            counts[a] += 1
            counts[b] += 1
            i, j = names.index(a), names.index(b)
            next_state = defaultdict(complex)
            for (w, f), z in state.items():
                for ((x, y), (e,), _), amp in turn(w[i], w[j], f[k]).items():
                    moved = list(w)
                    moved[i], moved[j] = x, y
                    next_state[tuple(moved), f[:k] + (e,) + f[k + 1 :]] += z * amp
            state = next_state
        if tuple(counts[n] for n in SENSORS) == STOPS[len(out)]:
            rates = dict.fromkeys(names, 0.0)
            for (w, _), z in state.items():
                rates[names[w.index(0)]] += abs(z) ** 2
            out.append(
                [rates[n] for n in SENSORS]
                + [sum(rates[n] for n in names if n not in SENSORS)]
            )
            if len(out) == len(STOPS):
                return np.array(out)
    raise AssertionError("Detector visits missing")


if __name__ == "__main__":
    import math

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--join", type=Path)
    args = parser.parse_args()
    if args.archive:
        join = args.join or args.archive.parents[1] / "receiver-analysis/v5-matched.bin"
        print(json.dumps(extract(args.archive, join), indent=2))
    else:
        records, order, q = read()
        for stop in STOPS:
            print(stop, past(order, stop))
        print("Views", len(list(geometry(records))), "Arrival bounds", transfer(math))
        print(example(order, q))
