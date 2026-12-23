"""Run Rays from the marked programme. Frozen books are checked only after delivery."""
import argparse
import gzip
from hashlib import sha256
from itertools import islice
import json
from pathlib import Path

import numpy as np

from . import law, rings
from .projection import dot_code
from .screen import screens

RECORDS = Path(__file__).resolve().parent / "records"
SEEDS = (23122631, 23122632)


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


def verify(mesh, index, laps, previous=None):
    """Check the legal reversal, silence, agreement, inherited readings and costs."""
    _, adj, frames, at, _, edges = mesh
    result = rings.run(mesh, index, laps)
    assert result == rings.run(mesh, index, laps, reverse=True)
    empty, quiet = rings.run(mesh, index, laps, setting=law.phi)
    assert not empty and not any(quiet.values())
    reports, logs = result
    final = law.read(logs[0])
    assert len(edges) == len(adj) * 3 and final.keys() == reports.keys() == edges.keys()
    code = calibration()
    readings, local = {}, {}
    for key, (authors, words) in reports.items():
        offered = tuple(
            law.rechart(w, frames[u, key[0]], law.ports)
            for u, w in zip(authors, words, strict=True)
        )
        assert (offered[0] != offered[1]) == (key[1] == 1)
        assert final[key][0] == final[key][1] and final[key][0] in offered
        assert all(code[w][0] == laps[key[0]][0][key] for w in offered)
        readings[key] = authors, offered

    for h, log in logs.items():
        assert law.read(log) == final
        local[h] = law.read(log, through=2)
        assert local[h] == {k: w for k, w in final.items() if k[0] in at[h]}

    if previous is not None:
        old, initial, settled = previous
        for key, (authors, words) in old.items():
            new, offered = readings[key]
            assert tuple(x // 4 for x in new) == authors and offered == words
            assert final[key] == settled[key]
        for h, book in initial.items():
            inherited = {}
            for child in range(4 * h, 4 * h + 4):
                for k, slots in local[child].items():
                    if k in old:
                        law.receive(inherited, k, slots)
            assert inherited == book

    # Rank of the final visible address on each independent lap is the
    # number of agreements certified on it by that prefix (see A3.md).
    prefixes = gaps = bits = 0
    for log in logs.values():
        visible = {}
        for _, additions in log:
            for a, rank in additions:
                visible.setdefault(a, set()).add(rank)
            prefixes += 1
            bits += sum(max(r) for r in visible.values())
            gaps += int(any(max(r) - min(r) + 1 > len(r) for r in visible.values()))

    free = 0
    for path, _ in laps.values():
        prior = None
        for key in path:
            q, s = code[final[key][0]]
            corr = 0 if prior is None else dot_code(prior[0], q)
            if abs(corr) == 5:
                assert 5 * s == corr * prior[1]
            else:
                free += 1
            prior = (q, s)
    stats = dict(contacts=len(final), prefixes=prefixes, gaps=gaps,
                 free_signs=free, a3_minimum_bits=bits)
    return result, (readings, local, final), stats


def release(index, homes=80):
    """A fine programme inherits the starting side of each old corner."""
    if homes not in (20, 80):
        raise ValueError("Rays supports 20 and 80 homes")
    previous = starts = None
    for screen in islice(screens(), 1 if homes == 20 else 2):
        mesh, starts, laps = rings.programme(screen, index, starts)
        result, previous, stats = verify(mesh, index, laps, previous)
        doc = dict(
            seed=index,
            starts=starts,
            edges=sorted(mesh[5].items()),
            laps=[[a, list(qs.items()), swap] for a, (qs, swap) in sorted(laps.items())],
            **archive(result),
        )
        raw = (json.dumps(doc, sort_keys=True) + "\n").encode()
        n = len(mesh[1])
        if index in SEEDS:
            name = RECORDS / f"ring{n}_{index}.json.gz"
            if raw != gzip.decompress(name.read_bytes()):
                raise ValueError(f"Changed release for {name.name}")
        yield dict(seed=index, homes=n, sha256=sha256(raw).hexdigest(),
                   matched_release=index in SEEDS, **stats), result[1]
    assert n == homes


def main():
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, help="Run one programme, including a new seed")
    parser.add_argument("--homes", type=int, choices=(20, 80), default=80)
    parser.add_argument("--observer", type=int, help="Also show the selected home's full journal")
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
