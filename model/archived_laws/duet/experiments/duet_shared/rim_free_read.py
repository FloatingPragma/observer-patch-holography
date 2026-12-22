"""Check native launch records and read reunion addresses from public receipts."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from hashlib import sha256
import json
from math import lgamma, log, log1p, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as duet

from . import candidate, echo, flight, fork_audit, rim_field, rim_read, rim_release


def replay(record, rows):
    a, b = record["pair"]
    loads = [1] * 20
    loads[a], loads[b] = 0, 2
    sim = duet.LocalRepair(loads, *flight.layout())
    sim.reserve2.fill(6)
    sim.energy2 = sim.total()
    hands = [duet.OPENING.copy() for _ in loads]
    shared = record["law"] == candidate.NAME
    rng = np.random.default_rng(record["seed"])
    for k, row in enumerate(rows):
        draw = rng.random()
        kind = "load" if draw < 0.65 else ("face" if draw < 0.9 else "reserve")
        op = duet.Opportunity(
            kind,
            int(rng.integers(12 if kind == "face" else 30)),
            int(rng.integers(5 if kind == "face" else 2)),
        )
        fork_audit.check_event(sim, hands, rng, shared, op, row)
        assert bool(8 in sim.reserve2) == (k + 1 == len(rows))
    return int(np.argmax(sim.reserve2))


def counts(rows):
    """Only ready answers of designated holders. There are none before the split."""
    return rim_read.ticks(
        (kind, choice, homes, [r[2] == "ready" for r in answers], before[1])
        for kind, _, choice, homes, before, _, answers, _ in rows
    )


def review(folder, record):
    rows = echo.packet(folder, record)
    h = replay(record, rows)
    pair, receiver = rim_release.observed(rows)
    assert h == receiver and pair == sorted(record["pair"])
    clocks = counts(rows)
    # Independent tally indexed by the home on the answer, ignoring other clocks.
    tally = {"load": 0, "face": 0}
    for kind, _, choice, homes, before, _, answers, _ in rows:
        if kind in tally and before[1][choice] == 7:
            answer = answers[choice]
            assert answer[:2] == ["readiness", homes[choice]]
            tally[kind] += int(answer[2] == "ready")
    assert clocks == [tally["load"], tally["face"]]
    return [record["law"], pair, receiver, clocks]


def log_e(load, face, rate):
    """Log likelihood ratio for uniform mixing over possible load fractions."""
    return (
        lgamma(load + 1)
        + lgamma(face + 1)
        - lgamma(load + face + 2)
        - load * log(rate)
        - face * log1p(-rate)
    )


def score(rows):
    assert [(name, pair) for name, pair, h, ticks in rows] == [
        (name, sorted(pair)) for name, pair, _ in rim_release.designs()
    ]
    out = {}
    for law in flight.LAWS:
        x = np.array(
            [rim_field.cosines(pair)[h] for name, pair, h, _ in rows if name == law]
        )
        assert len(x) == 600
        clocks = np.array([c for name, _, _, c in rows if name == law])
        load, face = map(int, clocks.sum(axis=0))
        delta = clocks[:, 0] - 13 / 5 * clocks[:, 1]
        second = delta**2 - (13 / 5) * clocks.sum(axis=1)
        out[law] = dict(
            n=len(x),
            mean=float(x.mean()),
            se=float(x.std(ddof=1) / sqrt(len(x))),
            radius=sqrt(2 * log(2 / 0.025) / len(x)),
            marks=[load, face],
            residual=float(delta.mean()),
            se_residual=float(delta.std(ddof=1) / sqrt(len(x))),
            second=float(second.mean()),
            se_second=float(second.std(ddof=1) / sqrt(len(x))),
            log_e=log_e(load, face, 13 / 18),
            log_equal=log_e(load, face, 0.5),
        )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--workers", type=int, default=4)
    args = p.parse_args()
    folder = args.base / "free"
    raw = (folder / "manifest.json").read_bytes()
    data = json.loads(raw)
    runs = data.pop("runs")
    assert (
        data
        == json.loads((folder / "inputs.json").read_bytes())
        == rim_release.inputs(args.base)
    )
    assert [(r["law"], tuple(r["pair"]), r["seed"]) for r in runs] == list(
        rim_release.designs()
    )
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = list(pool.map(partial(review, folder), runs, chunksize=4))
    with (args.base / "free_clocks.json").open("xb") as f:
        f.write(flight.encode(dict(manifest=sha256(raw).hexdigest(), records=rows)))
    print(json.dumps(score(rows), indent=2))
