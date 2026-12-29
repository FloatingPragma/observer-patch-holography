"""Run ordinary service without mounting, pausing or selecting any issue."""

from collections import Counter
from dataclasses import replace
from hashlib import sha256
import argparse
from itertools import combinations
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import infer  # noqa: E402
import run as panels  # noqa: E402
from opening import prepare  # noqa: E402

lab, sphere = panels.lab, panels.sphere


def cards(bank, previous, graph, ids):
    reports = {}
    for u, row in graph.items():
        i = ids[u]
        word = bank.words(i)[int(previous[i]):] & 7
        out = word[word < 3]
        assert len(out) and word.max() < 6
        h = int(out[0])
        assert (out == (h + np.arange(len(out))) % 3).all()
        before = word[:int((word < 3).argmax())]
        priority = bank.priority[i].tolist()
        mask, ins = 0, []
        for k, v in enumerate(row):
            if v is None or (bank.a.level == 202 and sphere.drain(v // 2)):
                assert bank.near[i, k] == bank.a.sink
                ins.append(0)
            else:
                assert bank.near[i, k] == ids[v]
                value = 3 + priority.index(ids[v])
                ins.append(int(np.count_nonzero(word == value)))
                if value in before:
                    mask |= 1 << k
        assert sum(ins) + len(out) == len(word) and mask.bit_count() == len(before)
        reports[u] = [h, len(out), mask, *ins]
    return reports


def survey(base, graph, ids, menu, reverse, patch):
    budget = Counter()
    for grants in menu:
        budget.update({ids[u]: n for u, n in grants.items()})
    bank = sphere.reserve(base, budget)
    readings = [[], []]
    for grants in menu:
        previous = bank.credit + bank.debit
        sphere.advance_reserved(bank, {ids[u]: n for u, n in grants.items()}, reverse=reverse)
        assert bank.settled
        if patch:
            panels.snapshot(bank, ids, previous, {})
        reports = cards(bank, previous, graph, ids)
        for u, (h, n, _, *ins) in reports.items():
            assert n == sum(ins) + grants.get(u, 0)
            for v, sent in zip(graph[u], infer.spread(h, n), strict=True):
                if v in graph:
                    assert sent == reports[v][3 + graph[v].index(u)]
        for lane in (0, 1):
            if not patch or lane != next(iter(grants)) % 2:
                readings[lane].append([reports[u] for u in sorted(graph) if u % 2 == lane])
    return bank, readings


def challenge(base, graph, grants, reverse):
    bank = sphere.reserve(base, grants)
    sphere.advance_reserved(bank, grants, reverse=reverse)
    assert bank.settled
    sent, received = {}, {}
    for u in sorted(graph):
        w = bank.words(u)[len(base.words(u)):] & 7
        counts = np.bincount(w, minlength=6).tolist()
        assert len(counts) == 6
        sent[u] = counts[:3]
        for j, v in enumerate(bank.priority[u]):
            if v >= 0:
                received[int(v), u] = counts[j + 3]
    for u, row in graph.items():
        for k, v in enumerate(row):
            if v is not None:
                assert sent[u][k] == received[u, v]
    return [sent[u] for u in sorted(graph)]


def surveyed(level, varied, reverse):
    mesh = prepare(level)
    if varied:
        rng = np.random.default_rng(10802 + level)
        stock = rng.integers(1, 8, size=len(mesh.stock), dtype=np.int32)
        stock[~mesh.active] = 0
        hand = rng.integers(0, 3, size=len(mesh.hand), dtype=np.int32)
        mesh = replace(mesh, stock=stock, hand=hand)
    graph = {int(u): [int(v) if v != mesh.sink else None for v in mesh.near[u]]
             for u in np.flatnonzero(mesh.active)}
    ids = {u: u for u in graph}
    base = sphere.Settlement(mesh).advance(reverse=reverse)
    menu = infer.whole_menu(graph, 0) + infer.whole_menu(graph, 1)
    bank, reports = survey(base, graph, ids, menu, reverse, False)
    return base, graph, bank, reports


def whole(level, varied, reverse, all_pairs=False):
    base, graph, bank, reports = surveyed(level, varied, reverse)
    if all_pairs:
        donations = [[u] for u in sorted(graph)]
        donations.extend([u, v] for u, v in combinations(sorted(graph), 2))
        return dict(reports=reports, counts=[challenge(bank, graph, g, reverse) for g in donations])
    return dict(level=level, varied=varied, graph=graph, history=base.fingerprint(),
                reports=reports, tests=[challenge(bank, graph, g, reverse)
                                        for g in infer.challenges(graph)])


def cycle(reverse):
    # Designed after searching for a balanced but unreachable proposal.
    mesh = prepare(0)
    graph = {int(u): [int(v) if v != mesh.sink else None for v in mesh.near[u]]
             for u in np.flatnonzero(mesh.active)}
    hand = mesh.hand.copy()
    hand[sorted(graph)] = list(map(int, "12120122210012100020110101210202220000"))
    bank = sphere.Settlement(replace(mesh, stock=mesh.active.astype(np.int32),
                                      hand=hand)).advance(reverse=reverse)
    return [challenge(bank, graph, g, reverse) for g in ([21], [32], [21, 32])]


def inputs(mesh, ids, graph):
    for label, opening, menu, _ in panels.openings(mesh, ids):
        yield label, opening, menu
    sites = sorted(set(graph) | {v for row in graph.values() for v in row
                                if not sphere.drain(v // 2)})
    indexes = [ids[u] for u in sites]
    for seed in range(7200, 7212):
        rng = np.random.default_rng(seed)
        stock = np.zeros_like(mesh.stock)
        hand = mesh.hand.copy()
        stock[indexes] = rng.integers(2, size=len(sites))
        hand[indexes] = rng.integers(3, size=len(sites))
        yield str(seed), replace(mesh, stock=stock, hand=hand), {
            k: panels.MENU[k] for k in ("blank", "plus", "minus", "opposite")
        }


def patch(width, priority):
    graph = {u: sphere.chart(u) for u in lab.SITES}
    menu = infer.partial_menu(graph, 0) + infer.partial_menu(graph, 1)
    mesh, ids, _ = lab.assemble(width, priority, False)
    cases = {}
    for label, opening, settings in inputs(mesh, ids, graph):
        parked = sphere.Settlement(opening).advance()
        for name, grants in settings.items():
            base, _ = lab.measure(parked, ids, grants, {})
            full, _ = lab.measure(base, ids, sorted(graph), {})
            _, reports = survey(full, graph, ids, menu, bool(priority), True)
            cases[f"{label}/{name}"] = reports
    return cases


def save(name, value, record):
    path = HERE / (name + ".json.gz")
    raw = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    if record and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(name, len(value), sha256(raw).hexdigest(), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--only", choices=["whole", "patch", "pairs", "cycle"])
    args = cli.parse_args()
    if args.only in (None, "cycle"):
        control = cycle(False)
        assert control == cycle(True)
        save("cycle", control, args.record)
    if args.only in (None, "pairs"):
        pairs = []
        for varied in (False, True):
            result = whole(0, varied, False, all_pairs=True)
            assert result == whole(0, varied, True, all_pairs=True)
            pairs.append(result)
        save("pairs", pairs, args.record)
    if args.only in (None, "whole"):
        spheres = []
        for level in range(4):
            for varied in (False, True):
                result = whole(level, varied, False)
                assert result == whole(level, varied, True)
                print(level, varied, result["history"], flush=True)
                spheres.append(result)
        save("spheres", spheres, args.record)
    if args.only in (None, "patch"):
        baseline = patch(22, 0)
        for width, priority in ((22, 1), (27, 0), (27, 1)):
            assert patch(width, priority) == baseline
            print("Matched", width, priority, flush=True)
        save("patch", baseline, args.record)
