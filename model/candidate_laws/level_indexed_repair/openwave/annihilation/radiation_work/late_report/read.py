"""Reconstruct every offered pair page from the two endpoints of paid tickets."""

from collections import Counter
from graphlib import TopologicalSorter
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parents[3] / "experiments/particle_identification/photon/exchange"
decode = runpy.run_path(str(EXCHANGE / "read.py"))["decode"]
A, B, MIXER, WRITER, RELAY, PAYER, LISTENER = 1679, 1689, 1676, 1666, 1671, 1281, 7296
PAIR_MASKS = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)
MASKS = {
    "distinct": {A: 1, B: 2, RELAY: 4},
    "swapped": {A: 2, B: 1, RELAY: 4},
    "no-passage": {A: 1, B: 2},
    "same-mark": {A: 1, B: 1, RELAY: 4},
    "at-payer": {A: 1, B: 2, PAYER: 4},
    "at-listener": {A: 1, B: 2, LISTENER: 4},
    "unmarked": {},
}
THREE = ("together", "B-intake", "B-cleared")
TIMINGS = (*THREE, "A-intake", "A-cleared", "A-only", "B-only", "dark")


def reconstruct(local, initial_masks):
    dependencies, sent, received, events = {}, {}, {}, {}
    for site, book in local.items():
        used = Counter()
        for incoming, peer, mask, credit, index in book:
            event = site, index
            dependencies[event] = [(site, index - 1)] if index > 1 else []
            used[incoming, peer] += 1
            origin, end = (peer, site) if incoming else (site, peer)
            ticket = origin, end, used[incoming, peer]
            (received if incoming else sent)[ticket] = event
            events[event] = incoming, ticket, mask, credit
    for ticket, event in received.items():
        dependencies[event].append(sent[ticket])
    masks = Counter(initial_masks)
    pages = {u: {} for u in local}
    offers = {}
    for event in TopologicalSorter(dependencies).static_order():
        u, index = event
        incoming, ticket, word_mask, credit = events[event]
        if not incoming:
            assert masks[u] == word_mask
            offers[ticket] = word_mask, pages[u].copy()
            continue
        delivered_mask, offered = offers[ticket]
        assert delivered_mask == word_mask
        joined = delivered_mask | masks[u]
        if joined != masks[u] and joined in PAIR_MASKS:
            assert joined not in pages[u]
            pages[u][joined] = ((u, credit),)
        masks[u] = joined
        for pair, path in offered.items():
            if pair not in pages[u]:
                pages[u][pair] = path + ((u, credit),)
    return pages, masks


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    doors = {int(u): contacts for u, contacts in data["doors"].items()}
    cases = data["cases"]
    keys = product(("primary", "held"), (2, 0, 15, 42), MASKS, TIMINGS)
    assert set(cases) == {"/".join(map(str, key)) for key in keys}
    readings = {}
    for key, case in cases.items():
        device, opening, marks, timing = key.split("/")
        science, query = case["science"], case["query"]
        local, exits, _ = decode(science, doors, 653)
        count = {"dark": 0, "A-only": 1, "B-only": 1}.get(timing, 2)
        assert len(exits) == count
        at_second = case["atSecond"]
        if at_second is not None:
            assert all(science[u].startswith(t) for u, t in at_second.items())
            first, cleared, _ = decode(at_second, doors, 653)
            assert len(cleared) == int(timing.endswith("cleared"))
            if timing.endswith("intake"):
                assert len(first[MIXER]) == 1 and first[MIXER][0][:2] == (
                    True,
                    A if timing.startswith("A") else B,
                )
        q, losses, _ = decode(query, doors, 653)
        assert not losses and len(q[PAYER]) == 3 and all(not t[0] for t in q[PAYER])
        assert {t[1] for t in q[PAYER]} == set(doors[PAYER])
        assert len(q[LISTENER]) == 1 and q[LISTENER][0][:2] == (True, PAYER)
        whole = {
            u: science.get(u, "") + query.get(u, "")
            for u in science.keys() | query.keys()
        }
        history, _, _ = decode(whole, doors, 653)
        pages, masks = reconstruct(history, MASKS[marks])
        frames = pages[LISTENER]
        assert (
            sorted([PAIR_MASKS.index(p), *path[0]] for p, path in frames.items())
            == case["originals"]
        )
        path = frames.get(3, ())
        readings[device, int(opening), marks, timing] = {
            "credit": history[LISTENER][-1][3],
            "priorEntries": len(local.get(LISTENER, ())),
            "queryWord": query[str(LISTENER)],
            "mask": masks[LISTENER],
            "page": list(path[0]) if path else None,
            "path": [list(e) for e in path],
        }
    for marks in ("distinct", "swapped"):
        for date, timing in enumerate(THREE, 1):
            report = readings["held", 2, marks, timing]
            assert report["priorEntries"] == 0 and report["credit"] == 1
            assert report["queryWord"] == "3b" and report["mask"] == 7
            assert report["path"] == [
                [WRITER, date],
                [RELAY, 1],
                [1664, 1],
                [PAYER, 1],
                [LISTENER, 1],
            ]
            assert cases[f"held/2/{marks}/{timing}"]["originals"] == [[0, WRITER, date]]

    def pages(device, opening, marks, timings):
        return [readings[device, opening, marks, timing]["page"] for timing in timings]

    expected = {
        "at-payer": [1664, 1],
        "at-listener": [PAYER, 1],
        "no-passage": [LISTENER, 1],
        "same-mark": None,
        "unmarked": None,
    }
    for marks, page in expected.items():
        assert pages("held", 2, marks, THREE) == [page] * 3
    reversed_order = ("A-intake", "A-cleared")
    assert pages("held", 2, "distinct", reversed_order) == [[WRITER, 1]] * 2
    for timing in reversed_order:
        assert cases[f"held/2/distinct/{timing}"]["originals"] == [[0, WRITER, 1]]
        assert readings["held", 2, "distinct", timing]["queryWord"] == "3b"
    assert pages("held", 2, "distinct", ("A-only", "B-only", "dark")) == [None] * 3
    assert pages("primary", 2, "distinct", THREE) == [[1286, 1], [1286, 1], [WRITER, 3]]
    for opening in (0, 15, 42):
        assert pages("held", opening, "distinct", THREE) == [None] * 3
    return readings


if __name__ == "__main__":
    readings = check()
    for timing in TIMINGS:
        print(timing, readings["held", 2, "distinct", timing])
