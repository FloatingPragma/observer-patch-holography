"""Price each part of a path only once between repeated arrivals."""

from itertools import groupby
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from .. import records
from ..cycles import paths, prices, work

HERE = Path(__file__).parent
PIN = "d98f9f641a3edb31a84e1ee5315ad653f20b54c4e540db47fe5765bb235d4af5"


def returns(track, peers, hands, changes, strict=False):
    """A matching endpoint is a whole write on the same uninterrupted track."""
    moves, marks = [], {}
    for t, events in groupby(track["events"], key=lambda event: event[0]):
        if t == len(hands):
            break
        row = list(events)
        hops = [(i, e, a, b) for i, (_, e, a, _, b) in enumerate(row) if a != b]
        for _, e, a, b in hops:
            moves.append((t, e, track["sign"] if b < a else -track["sign"]))
        if len(hops) != 1:
            continue
        i, e, a, b = hops[0]
        left = int(np.flatnonzero(peers[t - 1, a] == b).item())
        right = int(np.flatnonzero(peers[t - 1, b] == a).item())
        # A same-sign meeting can split this path partway through a write.
        if i != left or len(row) - i - 1 != 2 - right:
            continue
        signs = tuple(int(v) for v in hands[t - 1, [a, b]])
        if not all(abs(s) == 1 for s in signs):
            raise ValueError("missing hand reset on arrival")
        if strict and max(changes[t - 1, a], changes[t - 1, b]) != 1:
            continue
        key = (a, b, left, right, *signs) if strict else (a, b)
        if key in marks:
            start, count = marks[key]
            yield (b, (start, e), (t, e), moves[count:])
            marks.clear()
        marks[key] = t, len(moves)


def classify(trip, flux):
    """Separate edge sharing from a nonzero sum around a closed route."""
    _, (start, _), (stop, _), moves = trip
    edges = sorted({e for _, e, _ in moves})
    gains = flux[start:stop, edges]
    if np.count_nonzero(gains) != len(moves):
        return "shared"
    return "circulation" if np.any(gains.sum(axis=0)) else "retrace"


def self_cost(trip):
    """Quadratic electric increment of the trip's own transfers alone."""
    net = {}
    for _, edge, gain in trip[-1]:
        net[edge] = net.get(edge, 0) + gain
    return sum(v * v for v in net.values()) / 12


def loop_price(mesh, tape, selected, row):
    """On isolated retraces both the entering signal and the self term cancel."""
    _, Z = prices.instruments(tape)
    B = prices.kick_matrix(mesh)
    r = (selected - prices.suffix(selected)) / 6
    for price, weight in (("first", r), ("mid", r - selected / 12)):
        q = (B.T @ weight.T).T
        value = prices.dot(q, Z)
        variance = prices.LOOP_VAR * prices.sq(q)
        electric = row[price]["electric"]
        row[price]["loop"] = prices.reading(value, variance)
        row[price]["difference"] = prices.reading(
            electric["value"] - value, electric["se"] ** 2 + variance
        )


def score(info, tape, hands):
    tracks, mesh, f = paths.follow(info, tape["lab"])
    words = sphere._codes(info).reshape(mesh.n, len(f), 3).transpose(1, 0, 2)
    changes = (words // 27 != words // 3 % 3).sum(axis=2)
    np.testing.assert_array_equal(changes > 0, abs(hands) == 1)

    def trips(strict):
        return [
            r for p in tracks for r in returns(p, tape["lab"], hands, changes, strict)
        ]

    primary = trips(False)
    panels = dict(
        single=primary, matched=trips(True), retrace=[], circulation=[], shared=[]
    )
    for r in primary:
        panels[classify(r, f)].append(r)
    data = {}
    for name, events in panels.items():
        F = paths.selected(f, mesh, events)
        result = prices.measure(mesh, tape, f, F)
        if name == "retrace":
            loop_price(mesh, tape, F, result)
        data[name] = dict(
            returns=len(events),
            digest=paths.past.digest(events),
            self_cost=sum(map(self_cost, events)),
            **result,
        )
    return data


def run():
    root = records.ROOT
    if records.booking.digest(root / "manifest.json") != PIN:
        raise ValueError("changed archive")
    manifest = json.loads((root / "manifest.json").read_bytes())
    receipts = json.loads((root / "receipts.json").read_bytes())
    cases, pooled = {}, {}
    for policy in ("shuttle", "spindle"):
        rows = []
        for seed in range(114093, 122093, 1000):
            key = f"{policy}/L2-{seed}/quiet"
            info, tape, hands, seals = records.receive(
                root, key, manifest["cases"][key]
            )
            if receipts[key] != seals or [s["receiver"] for s in seals] != [0, 319]:
                raise ValueError("failed delivery")
            cases[key] = score(info, tape, hands)
            rows.append(cases[key])
        pooled[policy] = work.totals(rows)
        for name, summary in pooled[policy].items():
            summary["self_cost"] = sum(r[name]["self_cost"] for r in rows)
    return dict(manifest=PIN, cases=cases, pooled=pooled)


if __name__ == "__main__":
    result = run()
    (HERE / "work.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    for policy, rows in result["pooled"].items():
        for name, row in rows.items():
            print(
                policy,
                name,
                row["returns"],
                row["moves"],
                row["first"]["joint"],
                row["mid"]["joint"],
            )
