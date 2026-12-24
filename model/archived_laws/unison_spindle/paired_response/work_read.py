"""Work, weak motion and carried signs on the same recorded transfers."""

import argparse
from collections import Counter
import json
from math import erfc, exp, expm1, log, sqrt
from pathlib import Path
from statistics import NormalDist

import numpy as np

from ...unison_loom import balance
from . import phase, work_packets
from .boundary import log_e
from .read import delivery
from .run import HANDS
from .work import PULSES, QUIET, WorkPanel


def source(g, close, force, B):
    """The opening mean selected this move. The previous close did not."""
    diff = np.diff(close, axis=0, prepend=np.zeros_like(close[:1]))
    weights = g.copy()
    weights[:-1] -= g[1:]
    return dict(
        signal=float(np.sum(g * (diff + force))),
        noise=float(3 * np.sum(weights**2) + (39 / 25) * np.sum((g @ B) ** 2)),
    )


def log_probability(move, x):
    lp = -np.log(2) - np.maximum(0, x) / 3
    return np.where(move, lp, np.log1p(-np.exp(lp)))


def responses(p):
    _, _, flow, _, _, _, opening, closing, z, B = balance.observations(
        p.info, p.tape, p.signs
    )
    np.testing.assert_array_equal(flow, p.flux)
    force = z @ B.T
    prev = np.zeros_like(closing)
    prev[1:] = closing[:-1]
    result = {}
    for mark, tag in ((-1, "vacancy"), (1, "double")):
        eligible = p.odd & (p.mark == mark)
        g = flow * eligible
        # For an odd contact, upper minus lower entering load is +1 or -1.
        s = (2 * flow - p.winner)[eligible]
        moved = g[eligible] != 0
        if not (np.all(abs(s) == 1) and np.all(s[moved] == g[eligible][moved])):
            raise ValueError("Inconsistent offer")
        x = s * opening[eligible]
        actual = log_probability(moved, x + 1)
        result[tag] = dict(
            n=int(len(x)),
            moves=int(moved.sum()),
            responsive=int(np.sum(moved & (x + 1 > 0))),
            fair=float(np.sum(actual + np.log(2))),
            naive=float(np.sum(actual - log_probability(moved, x + 0.5))),
            reverse=float(np.sum(actual - log_probability(moved, 1 - x))),
            score=float(-np.sum(g * (opening - prev)) / 3),
            variance=float((2 * np.sum(g**2) - np.sum(g[0] ** 2)) / 3),
            **source(g, closing, force, B),
        )
    return result


def estimate(row):
    """Simultaneous over stopping times for the slope. Conditional on paths for gain."""
    trials, events, hits = row["n"], row["moves"], row["responsive"]
    slope = [(s * hits - log(2000)) / expm1(s) / (3 * trials) for s in (0.1, -0.1)]
    gain = row["signal"] / events
    width = NormalDist().inv_cdf(0.9995) * sqrt(row["noise"]) / events
    return dict(
        trials=trials,
        moves=events,
        gain=[gain, gain - width, gain + width],
        slope=[hits / (3 * trials), max(slope[0], 0), min(slope[1], 1 / 6)],
        moment=row["score"] / trials,
        independence=log_e(row["score"], row["variance"]),
        fair=row["fair"],
        naive=row["naive"],
        reverse=row["reverse"],
    )


def predict(p, shift):
    """Compute every second contact independently from a quiet replica."""
    starting = p.words[:, 0, -1] // 3 % 3
    loads = starting.copy()
    words = np.full((p.mesh.n, 3), -1)
    for group in p.mesh.visits:
        for edge in group:
            i, j = p.mesh.pair[edge]
            a, b = int(loads[i]), int(loads[j])
            x, y = (a + b) // 2, (a + b) // 2
            if (a + b) % 2:
                s = b - a
                cost = s * (p.opening[1, edge] + shift[edge]) + 1
                tail = erfc(s * p.contrast[1, edge] / sqrt(6))
                move = tail < exp(-max(0, cost) / 3)
                x, y = (b, a) if move else (a, b)
            k, l = p.mesh.slot[edge]
            words[i, k] = 27 * a + 9 * b + 3 * x + y
            words[j, l] = 27 * b + 9 * a + 3 * y + x
            loads[i], loads[j] = x, y
    return words


def pulse(quiet, changed, polarity):
    shift = polarity * quiet.drive()
    np.testing.assert_array_equal(quiet.words[:, 0], changed.words[:, 0])
    np.testing.assert_array_equal(quiet.signs[0], changed.signs[0])
    np.testing.assert_allclose(
        changed.close[0] - quiet.close[0], shift, atol=1e-12, rtol=0.0
    )
    np.testing.assert_allclose(
        changed.opening[1] - quiet.opening[1], shift, atol=1e-12, rtol=0.0
    )
    np.testing.assert_allclose(
        changed.contrast[1], quiet.contrast[1], atol=1e-12, rtol=0.0
    )
    np.testing.assert_array_equal(predict(quiet, shift), changed.words[:, 1])
    i = quiet.mesh.pair[:, 0]
    k = quiet.mesh.slot[:, 0]
    old = quiet.words[i, 1, k]
    new = changed.words[i, 1, k]
    same = old // 9 == new // 9
    direct = (old != new) & same
    delta = changed.flux[1] - quiet.flux[1]
    if np.any((delta * shift)[direct] >= 0):
        raise ValueError("A direct change followed the pulse")
    return dict(
        contacts=int(len(old)), direct=int(direct.sum()), propagated=int((~same).sum())
    )


def read(root):
    ledger = json.loads((root / "manifest.json").read_bytes())
    rows = {}
    count = 0
    for level, seed in QUIET:
        tag = f"L{level}-{seed}"
        for arm in (PULSES if level == 2 else ("work",)):
            incoming = []
            identities = []
            for hand in HANDS:
                name = f"{tag}-{hand}-{arm}"
                r = ledger[name]
                incoming.append(
                    delivery(
                        root / "records" / name,
                        r,
                        level,
                        seed,
                        receive=work_packets.receive,
                    )
                )
                identities.append((r["files"]["home.json"], r["files"]["pass.npz"]))
                count += 1
            if identities[0] != identities[1]:
                raise ValueError("Different controls")
            p = WorkPanel(*incoming[0])
            if arm != "work":
                rows[f"{tag}-{arm}"] = pulse(quiet, p, PULSES[arm])
                continue
            quiet = p
            result = responses(quiet)
            k, dst, marks, pred = phase.compare(*incoming[0][:2], panel=WorkPanel)
            for i, hand in enumerate(HANDS):
                for mark, key in ((-1, "vacancy"), (1, "double")):
                    sel = marks == mark
                    values = phase.score(pred[sel], i, incoming[i][2][k[sel], dst[sel]])
                    del values["other_source"]
                    result[f"{hand}_{key}"] = values
            rows[f"{tag}-{arm}"] = result
    if count != len(ledger):
        raise ValueError("Unexpected trials")
    return rows


def totals(rows):
    for group in ("L1", "L2", "L"):
        sums = {}
        for name, result in rows.items():
            if name.startswith(group) and name.endswith("-work"):
                for key, score in result.items():
                    sums.setdefault(key, Counter()).update(score)
        for key, row in sums.items():
            print(group, key, estimate(row) if "moves" in row else dict(row))
    for arm in ("positive", "negative"):
        total = Counter()
        for name, row in rows.items():
            if name.endswith("-" + arm):
                total.update(row)
        print(arm, dict(total))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    output = read(args.root)
    totals(output)
    (args.root / "report.json").write_bytes(
        (json.dumps(output, indent=2, allow_nan=False) + "\n").encode()
    )
