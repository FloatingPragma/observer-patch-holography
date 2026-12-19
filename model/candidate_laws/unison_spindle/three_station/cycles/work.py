"""Measure cycle work from both electrical instruments on the pinned deliveries."""

from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from ..matter import tracks
from . import budget

HERE = Path(__file__).parent
larger = tracks.larger


def returns(path, writes, whole=False):
    """First repeated held home after motion. A closing hold may start a new trip."""
    bookmarks, moves = {}, []
    events = path["events"]
    for i, (t, e, h, _, dest) in enumerate(events):
        if h != dest:
            moves.append((t, e, path["sign"] if dest < h else -path["sign"]))
            continue
        if whole:
            if i < 2 or any(
                j[0] != t or j[2] != h or j[4] != h for j in events[i - 2 : i]
            ):
                continue
        if h in bookmarks:
            first, count = bookmarks[h]
            if len(moves) > count:
                trip = moves[count:]
                if trip[0][0] > 1 and trip[-1][0] < writes:
                    yield (h, first, (t, e), trip)
                bookmarks.clear()
        bookmarks[h] = ((t, e), len(moves))


def digest(trips):
    raw = json.dumps(sorted(trips), separators=(",", ":"))
    return sha256(raw.encode()).hexdigest()


def linear(value, variance):
    return dict(value=float(value), se=sqrt(variance))


def ring_weights(mesh, w):
    """Map coefficients on signed edge kicks to weights on the noisy corner means."""
    out = np.zeros((len(w), mesh.corners))
    for c, ids, reverse in mesh.rings:
        out[:, c] = (w[:, ids] * np.where(reverse, -1, 1)).sum(2) * (2 / ids.shape[1])
    return out


def measure(mesh, tape, trips, reverse=False):
    """All coefficients share one complete history. Sum them before taking norms."""
    offers = [(t - 1, e, f) for _, _, _, trip in trips for t, e, f in trip]
    n = len(offers)
    F = np.zeros(tape["close"].shape)
    for k, e, f in offers:
        if not 0 < k < len(F) - 1 or F[k, e] != 0 or abs(f) != 1:
            raise ValueError("boundary, duplicate or invalid transfer")
        F[k, e] = f
    a, b = mesh.pair.T
    net = F.sum(axis=0)
    if np.any(np.bincount(a, net, mesh.n) != np.bincount(b, net, mesh.n)):
        raise ValueError("open return")
    report = dict(returns=len(trips), moves=n, digest=digest(trips))
    c = tape["close"][:-1]
    o = (tape["lo"][1:] + tape["hi"][1:]) / 2
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    for price, w, constant in (
        ("first", F[1:] / 6, n / 12),
        ("mid", (F[:-1] + F[1:]) / 12, 0.0),
    ):
        var = 3 * np.sum(w**2)
        y, x = (np.sum(w * a) + constant for a in [c, o])
        report[price] = dict(
            closing=linear(y, var),
            opening=linear(x, var),
            both=linear((x + y) / 2, var / 2),
            difference=linear(y - x, 2 * var),
        )
        if reverse:
            # Each two-transfer path goes out and back on the same edge.
            # Its intermediate contacts on this edge have no transfer.
            weight = np.zeros_like(F)
            for _, _, _, trip in trips:
                (t, e, f), (u, j, g) = trip
                if e != j or f != -g or t >= u:
                    raise ValueError("not a reversal")
                weight[t - 1 : u - 1, e] += f / 6
            if price == "mid":
                weight -= F / 12
            r = ring_weights(mesh, weight)
            reading = np.sum(r * z)
            v = (39 / 25) * np.sum(r**2)
            report[price].update(
                loop=linear(reading, v),
                electric_minus_loop=linear((x + y) / 2 - reading, var / 2 + v),
            )
    # A second check of the price difference, valid for every closed path.
    r = ring_weights(mesh, F / 12)
    reading = np.sum(r * z)
    v = (39 / 25) * np.sum(r**2)
    w = (F[1:] - F[:-1]) / 12
    report["price_gap"] = dict(
        loop=linear(reading, v),
        residual=linear(
            n / 12 + np.sum(w * (c + o) / 2) - reading, 1.5 * np.sum(w**2) + v
        ),
    )
    return report


def score(info, tape, account=False):
    paths, mesh = tracks.follow(info)
    trips = [x for p in paths for x in returns(p, info["passes"])]
    full = [x for p in paths for x in returns(p, info["passes"], True)]
    back = [x for x in trips if len(x[-1]) == 2]
    return dict(
        account=budget.estimate(mesh, tape, trips) if account else None,
        hold=measure(mesh, tape, trips),
        whole=measure(mesh, tape, full),
        reverse=measure(mesh, tape, back, True),
    )


def total(cases, panel):
    entries = [c[panel] for c in cases]
    out = {k: sum(e[k] for e in entries) for k in ("moves", "returns")}
    for price in ("first", "mid"):
        out[price] = {}
        for meter in entries[0][price]:
            terms = [e[price][meter] for e in entries]
            out[price][meter] = linear(
                sum(t["value"] for t in terms), sum(t["se"] ** 2 for t in terms)
            )
    return out


def run(root):
    data = {}
    for key in larger.KEYS:
        info, tape, signs, receipts = larger.read(root, "spindle", key)
        control, alt, hand, other = larger.read(root, "loom", key)
        if info != control or tape.keys() != alt.keys():
            raise ValueError("different histories")
        for k in tape:
            np.testing.assert_array_equal(tape[k], alt[k])
        data[key] = dict(
            record=info["records_sha256"],
            receivers=receipts,
            loom_receivers=other,
            changed_signs=int(np.count_nonzero(signs != hand)),
            writes=info["passes"],
            **score(info, tape, account=True),
        )
    cases = list(data.values())
    data["external"] = budget.combine([x["account"] for x in cases])
    for panel in ("hold", "whole", "reverse"):
        data["external"][panel] = total(cases, panel)

    return data


if __name__ == "__main__":
    data = run(Path(sys.argv[1]))
    (HERE / "work.json").write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
