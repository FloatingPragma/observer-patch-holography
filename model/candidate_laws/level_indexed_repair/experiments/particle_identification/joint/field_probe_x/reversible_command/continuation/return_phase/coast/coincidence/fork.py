"""Can any fixed duration per payer date all receipts at the gravity fork?"""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GEOMETRY = (
    next(p for p in HERE.parents if p.name == "experiments") / "source_cone_geometry"
)
TRANSFER = GEOMETRY / (
    "free_release/source_motion/approach/guide_control/after_source/"
    "radial_control/two_job_clocks/local_probe/clock_transfer"
)
G = run_path(str(TRANSFER / "affine/read.py"))
FORK = G["FORK"]


def receipts(site, book, pages, chart):
    """Cumulative payer counts starting at the powered comparison."""
    opening = len(bytes.fromhex(book["prior"][str(site)]))
    peers = chart[str(site)]["incoming"]
    events = []
    totals = Counter()
    readings = [None]
    for event in G["credits"](pages, chart, site, None):
        if event[1] <= opening:
            continue
        peer = peers[pages[site][event[1] - 1] % 8 - 3]
        totals[peer] += 1
        events.append(event)
        readings.append(totals.copy())
    return events, readings


def check_triple(ys, os, indices, f):
    i, j, k, u, v, w = indices
    # Y_i < O_u, O_v < Y_j, Y_k < O_w. The signed sum of the two
    # positive gaps below must have a positive coefficient somewhere.
    a = ys[k][f] - ys[j][f]
    b = ys[j][f] - ys[i][f]
    if min(a, b) <= 0:
        return None
    cy = {h: a * (ys[j][h] - ys[i][h]) - b * (ys[k][h] - ys[j][h]) for h in ys[-1]}
    co = {h: b * (os[w][h] - os[v][h]) - a * (os[v][h] - os[u][h]) for h in os[-1]}
    if max(*cy.values(), *co.values()) <= 0:
        return a, b, cy, co
    return None


def inspect(chart, study, book, example):
    o = study["drivers"][-1]
    (y,) = [h for h in chart[str(o)]["doors"] if h % 10**6 == 788051]
    (f,) = [h for h in chart[str(y)]["incoming"] if h % 10**6 == 788054]
    k = study["clocks"][str(o)]
    parents, pages = FORK["history"](book, chart)
    y_events, ys = receipts(y, book, pages, chart)
    o_events, os = receipts(o, book, pages, chart)
    lo, hi = FORK["project"](parents, o_events)
    # Retain the first Y credit after and last Y credit before each O bound.
    first, last = {}, {}
    for n, event in enumerate(y_events, 1):
        if event in lo:
            first.setdefault(lo[event], n)
        if event in hi:
            last[hi[event]] = n

    if example:
        assert [ys[n] for n in (17, 51, 184)] == [
            Counter({f: 9, o: 7, 12: 1}),
            Counter({f: 27, o: 23, 12: 1}),
            Counter({f: 97, o: 86, 12: 1}),
        ]
        assert [os[n] for n in (9, 29, 100)] == [
            Counter({k: 8, y: 1}),
            Counter({k: 26, y: 3}),
            Counter({k: 96, y: 4}),
        ]
        assert (hi[y_events[16]], lo[y_events[50]], hi[y_events[183]]) == (9, 29, 100)
        for site, entries, other, end in (
            (y, range(22, 24), o, 36),
            (o, range(101, 103), y, 63),
            (y, range(196, 200), o, 362),
        ):
            chain = [(site, e) for e in entries] + [(other, end)]
            assert all(x in parents[z] for x, z in zip(chain, chain[1:]))
        assert [y_events[n - 1][1] for n in (17, 51, 184)] == [22, 63, 196]
        assert [o_events[n - 1][1] for n in (9, 29, 100)] == [36, 101, 362]
        assert check_triple(ys, os, (17, 51, 184, 9, 29, 100), f) == (
            70,
            18,
            {f: 0, o: -14, 12: 0},
            {k: 0, y: -122},
        )
    for v, j in first.items():
        for (u, i), (w, n) in combinations(last.items(), 2):
            if i < j < n and u < v < w:
                indices = (i, j, n, u, v, w)
                if check_triple(ys, os, indices, f):
                    return indices
    raise AssertionError("No three-comparison exclusion")


def main():
    for archive, controls in (("books", ("full", "stop86")), ("late", ("late86",))):
        panels = FORK["READER"]["load"](TRANSFER / (archive + ".json.gz"))
        assert set(panels) == {"14", "18"}
        seen = {}
        for width in ("14", "18"):
            panel = panels[width]
            for guide in ("ring", "bypass"):
                for occ in ("0", "1"):
                    study = panel["trials"][guide][occ]
                    for funding in ("233", "222"):
                        for control in controls:
                            label = funding + "/" + control
                            key = guide, occ, label
                            witness = inspect(
                                panel["roster"],
                                study,
                                study["runs"][label],
                                key == ("ring", "0", "233/full"),
                            )
                            assert witness == seen.setdefault(key, witness)
                            print(width, *key, "Y then O credit triples", *witness)


if __name__ == "__main__":
    assert __debug__
    main()
