"""Run Return Vote. Frozen books are checked only after delivery."""

import argparse
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path

import numpy as np

from . import audit, law
from .frames import turns
from .instrument import phi
from .screen import screens

RECORDS = Path(__file__).resolve().parent / "records"
SEEDS = (23123001, 23123002)


def archive(result):
    # Save every payload verbatim. The dictionary is compression only, after settlement.
    inputs, history = result
    table = {}

    def code(slots):
        return table.setdefault(slots, len(table))

    logs = {
        h: [
            [wave, [[k, code(slots)] for k, slots in sorted(arrivals.items())]]
            for wave, arrivals in log
        ]
        for h, log in sorted(history.items())
    }
    return dict(
        local_inputs=[[k, *inputs[k]] for k in sorted(inputs)],
        journal=logs,
        slots=list(table),
    )


def calibration():
    """Lookup table of complete words from the calibrated two-probe actuator."""
    table = {
        law.expose(law.ports, s * np.eye(12)[q], law.P): (q, s)
        for q in law.ports
        for s in (-1, 1)
    }
    assert len(table) == 24
    return table


def verify(mesh, desk, seed, previous):
    _, adj, frames, at, _, edges = mesh
    result, trace = law.run(mesh, desk, seed)
    assert (result, trace) == law.run(mesh, desk, seed, reverse=True)
    reports, logs = result
    final = law.read(logs[0])
    assert len(final) == 3 * len(adj)
    assert final.keys() == reports.keys() == edges.keys() == desk.keys()
    assert all(law.read(log) == final for log in logs.values())

    def align(screen, inputs):
        return {
            k: tuple(
                law.rechart(w, screen[2][u, k[0]], law.ports)
                for u, w in zip(authors, words, strict=True)
            )
            for k, (authors, words) in inputs.items()
        }

    assert align(mesh, reports) == final
    assert all(a == b and a != law.blank for a, b in final.values())
    local = {h: law.read(log, 2) for h, log in logs.items()}
    for h, book in local.items():
        assert set(book) == {k for k in final if k[0] in at[h]}
    if previous is not None:
        old, published, attempts = previous
        assert all(final[k] == pair for k, pair in published.items())
        for h, book in old.items():
            union = {}
            for child in range(4 * h, 4 * h + 4):
                for k, slots in local[child].items():
                    if k in published:
                        law.receive(union, k, slots)
            assert book == union
        assert all(len(trace[a]) == n for a, n in attempts.items())

    group = sorted(turns)
    changes = {h: group[(h * 17 + 5) % len(group)] for h in logs}
    other_frames = {
        (h, a): tuple(f[changes[h].index(i)] for i in law.ports)
        for (h, a), f in frames.items()
    }
    alt = (*mesh[:2], other_frames, *mesh[3:])
    (shifted, journals), trials = law.run(alt, desk, seed)
    assert journals == logs and align(alt, shifted) == final
    assert {a: len(v) for a, v in trials.items()} == {
        a: len(v) for a, v in trace.items()
    }
    (empty, quiet), _ = law.run(mesh, desk, seed, setting=phi)
    assert not empty and not any(quiet.values())
    return result, trace, (local, final, {a: len(v) for a, v in trace.items()})


def release(index, homes=80):
    if homes not in (20, 80):
        raise ValueError("Expected a 20- or 80-home screen")
    previous = desk = None
    code = calibration()
    for screen in islice(screens(), 1 if homes == 20 else 2):
        mesh, desk = law.issue(screen, desk)
        result, trace, previous = verify(mesh, desk, index, previous)
        # JSON object keys are strings. Order both address maps lexically
        # to match the archived encoding, including "10" before "2".
        doc = dict(
            seed=index,
            attempts={str(a): t for a, t in trace.items()},
            **archive(result),
        )
        doc["journal"] = {str(h): pages for h, pages in doc["journal"].items()}
        raw = (json.dumps(doc, sort_keys=True, separators=(",", ":")) + "\n").encode()
        n = len(mesh[1])
        if index in SEEDS:
            name = RECORDS / f"free{n}_{index}.json.gz"
            if raw != gzip.decompress(name.read_bytes()):
                raise ValueError(f"Changed release for {name.name}")
        stats = audit.check(json.loads(raw), mesh[2], code)
        yield (
            dict(
                seed=index,
                homes=n,
                sha256=sha256(raw).hexdigest(),
                matched_release=index in SEEDS,
                **stats,
            ),
            result[1],
        )


def main():
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, help="Run one trial, including a new seed")
    parser.add_argument("--homes", type=int, choices=(20, 80), default=80)
    parser.add_argument(
        "--observer", type=int, help="Also show the selected home's full journal"
    )
    args = parser.parse_args()
    if args.observer is not None and not 0 <= args.observer < args.homes:
        parser.error("The observer must belong to the requested screen")
    for index in SEEDS if args.seed is None else (args.seed,):
        for stats, logs in release(index, args.homes):
            if args.observer is not None and stats["homes"] == args.homes:
                stats["observer"] = args.observer
                stats["additions"] = [
                    [[key, slots] for key, slots in sorted(page.items())]
                    for _, page in logs[args.observer]
                ]
            print(json.dumps(stats, sort_keys=True))


if __name__ == "__main__":
    main()
