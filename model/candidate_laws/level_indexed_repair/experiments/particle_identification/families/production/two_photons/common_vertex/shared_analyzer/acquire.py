"""Redeem one caught unit into a common reversible contact after the pair has settled."""

from collections import deque
from dataclasses import replace
import gzip
import json
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "acquire.py"))
S, LAB = SOURCE["S"], SOURCE["LAB"]
A, INLET, B = 32670734, 32670733, 32670729


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def routes(ring, starts):
    distance = dict.fromkeys(ring, 0)
    pending = deque(ring)
    while pending:
        u = pending.popleft()
        if distance[u] == 4:
            continue
        for v in S.chart(u):
            if v not in distance and not S.drain(v // 2):
                distance[v] = distance[u] + 1
                pending.append(v)
    # Preinstalled routes in the outer shell merge before the common inlet.
    to = {INLET: A}
    pending = deque([INLET])
    while pending:
        u = pending.popleft()
        for v in sorted(S.chart(u)):
            if distance.get(v) in (2, 3, 4) and v not in to:
                to[v] = u
                pending.append(v)
    paths = []
    for start in starts:
        path = [start]
        while path[-1] != A:
            path.append(to[path[-1]])
        paths.append(path)
    return paths


def acquire(width):
    original = load(SOURCE["PAIR"] / "books.json.gz")
    enrolled = load(HERE.parent / "controls.json.gz")
    sites = original["sites"]
    ring, rim = sites[:6], sites[6:12]
    paths = [[u, *p] for u, p in zip(rim, routes(ring, sites[12::2]), strict=True)]
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    names = {i: h for h, i in ids.items()}
    field_sites = {A, B, *S.chart(A), *S.chart(B)}
    watched = sorted(set(sites).union(field_sites, *paths))
    chart = {
        str(u): [list(S.chart(u)), [names[i] for i in mesh.priority[ids[u]] if i >= 0]]
        for u in watched
    }
    assert all(not S.drain(u // 2) for u in watched)
    live = np.zeros_like(mesh.stock)
    hands = np.zeros_like(mesh.hand)
    live[[ids[h] for h in ring]] = 1
    for j, u in enumerate(rim):
        for v in sites[12 + 2 * j : 14 + 2 * j]:
            hands[ids[v]] = S.chart(v).index(u)
    for path in paths:
        for u, v in zip(path, path[1:]):
            hands[ids[u]] = S.chart(u).index(v)
            if u not in rim:
                live[ids[u]] = 1
    assert live[ids[A]] == live[ids[B]] == 0
    hands[ids[A]] = S.chart(A).index(B)
    hands[ids[B]] = S.chart(B).index(A)

    def words(bank, previous=None):
        out = {}
        for u in watched:
            first = (
                0
                if previous is None
                else int(previous.credit[ids[u]] + previous.debit[ids[u]])
            )
            data = bank.words(ids[u])[first:].tobytes()
            if data:
                out[str(u)] = data.hex()
        paid = int(bank.debit.sum() + bank.credit.sum())
        if previous is not None:
            paid -= int(previous.debit.sum() + previous.credit.sum())
        assert sum(len(w) // 2 for w in out.values()) == paid
        return out

    def funded(bank, homes):
        grants = [ids[h] for h in homes]
        child = S.reserve(bank, grants)
        S.advance_reserved(child, grants)
        assert child.settled and not child.stock[mesh.sink]
        return child

    cases = {}
    baseline = S.Settlement(
        replace(mesh, stock=live.copy(), hand=hands.copy())
    ).advance()
    dark = {}
    currents = {"out": [A, A], "in": [B, B], "zero": [A, B]}
    for drive, grants in currents.items():
        field = funded(baseline, grants)
        dark[drive] = {
            "field": words(field, baseline),
            "one": [words(funded(field, [u]), field) for u in rim],
            "two": [words(funded(field, [u, u]), field) for u in rim],
        }

    for n, settings in enumerate(product(range(3), repeat=6)):
        hands[[ids[u] for u in ring]] = settings
        for axis in range(3):
            key = f"{n}/{axis}"
            encounter = enrolled[key][0]
            if not encounter:
                continue
            stock = live.copy()
            stock[ids[ring[axis]]] += 1
            stock[ids[ring[axis + 3]]] += 1
            bank = S.Settlement(replace(mesh, stock=stock, hand=hands.copy())).advance()
            # The enlarged instrument must preserve every original science word.
            idx = list(combinations_with_replacement(range(6), 2)).index(
                (axis, axis + 3)
            )
            old = original["pairs"][n][idx]
            science = words(bank)
            assert science == {str(sites[int(i)]): v for i, v in old.items()}
            ends = [i for i, a in enumerate(encounter["assays"]) if len(a) == 2]
            assert len(ends) == 2
            responses = {}
            for drive, grants in currents.items():
                field = funded(bank, grants)
                drive_words = words(field, bank)
                assert drive_words == dark[drive]["field"]
                shots = []
                for target, partner in (ends, ends[::-1]):
                    release = funded(field, [rim[target]])
                    late = words(release, field)
                    # Put the same one-grant price in the catcher beforehand.
                    # The science arrival alone must now release the product.
                    early = live.copy()
                    early[ids[rim[target]]] += 1
                    waiting = S.Settlement(
                        replace(mesh, stock=early, hand=hands.copy())
                    ).advance()
                    assert words(waiting) == {}
                    armed = funded(waiting, grants)
                    assert words(armed) == drive_words
                    free = funded(armed, [ring[axis], ring[axis + 3]])
                    direct = words(free, armed)
                    # Open the drive AFTER the same first live meeting. Only the
                    # requested field payer is serviced before ordinary clearance.
                    beginning = early.copy()
                    beginning[ids[ring[axis]]] += 1
                    beginning[ids[ring[axis + 3]]] += 1
                    vertex = S.Settlement(
                        replace(mesh, stock=beginning, hand=hands.copy())
                    )
                    h = ids[ring[encounter["worker"]]]
                    booked = bytes.fromhex(
                        encounter["prefix"][str(encounter["worker"])]
                    )
                    while len(vertex.words(h)) < len(booked):
                        assert not vertex.settled
                        vertex.advance(limit=1)
                    assert words(vertex) == {
                        str(sites[int(i)]): v for i, v in encounter["prefix"].items()
                    }
                    grant_ids = [ids[h] for h in grants]
                    armed_at_vertex = S.reserve(vertex, grant_ids)
                    S.advance_reserved(armed_at_vertex, grant_ids, limit=0)
                    if drive != "zero":
                        mounted = LAB["challenge"].__globals__["mounted"]
                        assert mounted(armed_at_vertex, [grant_ids[0]]) == 0
                    actual_drive = words(armed_at_vertex, vertex)
                    assert actual_drive == drive_words
                    resumed = S.reserve(armed_at_vertex, [])
                    resumed.advance()
                    assert resumed.settled
                    postvertex = words(resumed, armed_at_vertex)
                    shots.append(
                        {
                            "release": late,
                            "passage": direct,
                            "postvertex": postvertex,
                            "partner": LAB["challenge"](release, ids, rim[partner]),
                        }
                    )
                responses[drive] = {"drive": drive_words, "shots": shots}
            cases[key] = {"science": science, "ends": ends, "responses": responses}
    return dict(chart=chart, paths=paths, cases=cases, dark=dark)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates the archive once.")
    panel = acquire(8)
    assert panel == acquire(10)
    raw = json.dumps(panel, sort_keys=True, separators=(",", ":")).encode()
    filename = HERE / "releases.json.gz"
    if sys.argv[1:]:
        with filename.open("xb") as fp:
            fp.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(filename.read_bytes())
    print(len(panel["cases"]), "meetings replayed on two collars")
