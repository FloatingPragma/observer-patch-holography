"""Recover the admitted probe, oriented ring current and first-pair reports from tickets."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CATCH = HERE.parent / "converted_pair"
X, L, R, P = 32676889, 32676876, 32676866, 32676871
DONOR = 33363974
RING = (32676864, 32670721, 33358336, 33363969, 33360896, 32674305)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def trace(row):
    events = {int(u): bytes.fromhex(v[2]) for u, v in row["events"].items()}
    slot = {int(u): v for u, v in row["priority"].items()}
    neighbours = {int(u): v for u, v in row["neighbours"].items()}
    cursors = Counter()
    credits = {int(u): v[0] for u, v in row["events"].items()}
    labels = Counter({int(u): v for u, v in row["labels"].items()})
    pairs = dict.fromkeys(events)
    u = row["source"]
    path = [] if u is None else [u]
    while u is not None and cursors[u] < len(events[u]):
        w = events[u][cursors[u]]
        cursors[u] += 1
        assert w % 8 < 3 and w >> 3 == labels[u]
        v = neighbours[u][w % 8]
        r = events[v][cursors[v]]
        cursors[v] += 1
        credits[v] += 1
        assert 3 <= r % 8 < 6 and slot[v][r % 8 - 3] == u and r >> 3 == w >> 3
        joined = labels[v] | labels[u]
        if joined == 3 and joined != labels[v]:
            assert pairs[v] is None
            pairs[v] = [v, credits[v]]
        elif pairs[v] is None:
            pairs[v] = pairs[u]
        labels[v] = joined
        path.append(v)
        u = v
    assert all(cursors[u] == len(events[u]) for u in events)
    assert pairs == {int(u): val for u, val in row["pair"].items()}
    return path, pairs


def main():
    raw = load(HERE / "books.json.gz")
    assert set(raw) == {"1", "-1"}
    # Source 1940's earlier signed capture and the held 822-grant calibration.
    old = run_path(str(CATCH / "opened_x_read.py"))
    previous = load(CATCH / "opened_x.json.gz")
    gains = old["calibrate"](previous["settings"])
    old["flights"](previous["flights"], gains)
    assert gains[X] == -3
    stat = load(HERE.parents[1] / "static_response/books.json.gz")
    ring0 = stat["sites"][:6]
    assert list(RING) == ring0[-1:] + ring0[:-1]
    for turn, rows in raw.items():
        for case in ("blank", "flight"):
            visible = {}
            for sense in (-1, 1):
                for tags, openings in (
                    ("ordered", ("source", "short", "off")),
                    ("quiet", ("source",)),
                    ("joined", ("source",)),
                    ("two", ("source",)),
                ):
                    for opening in openings:
                        row = rows[f"{case}/{sense}/{tags}/{opening}"]
                        count = 0 if case == "blank" else {1: 5167, -1: 5169}[int(turn)]
                        assert row["capture"][:2] == [count, count]
                        path, pair = trace(row)
                        if opening == "off":
                            assert not path and pair[X] is None
                            continue
                        receiver = L if case == "flight" else X
                        assert path[-1] == receiver
                        arc = [v for v in path if v in RING]
                        full = list(RING[1:] if sense == 1 else RING[:0:-1]) + [RING[0]]
                        assert arc == (full if opening == "source" else full[1:])
                        signed = sum(
                            1 if RING[(RING.index(a) + 1) % 6] == b else -1
                            for a, b in zip(arc, arc[1:])
                        )
                        assert signed == sense * (len(arc) - 1)
                        assert path[path.index(RING[0]) :] == [RING[0], P, R, X] + (
                            [L] if case == "flight" else []
                        )
                        if opening == "source":
                            assert path[0] == DONOR and path.index(X) == 15
                        xdate = 2 if case == "flight" else 1
                        if tags == "ordered":
                            writer = RING[5 if sense == 1 else 1]
                            assert pair[X] == [writer, 1] and pair[receiver] == [
                                writer,
                                1,
                            ]
                        elif tags == "two":
                            assert pair[X] == [X, xdate]
                            if receiver != X:
                                assert pair[L] == [L, 1]
                        else:
                            assert pair[X] is None and pair[receiver] is None
                        for u in (X, L):
                            observation = row["events"][str(u)]
                            key = (tags, u)
                            assert visible.setdefault(key, observation) == observation
                            if tags == "joined":
                                assert visible["ordered", u] == observation
            assert len(rows) == 24
    print(
        "Both original captures and all 48 probe exposures: matching bilateral tickets."
    )
    print("Signed ring currents −5/+5, common aperture, 15 transfers to X.")
    print(
        "X and L read opposite authors on identical receipt words. Joined and two-label controls verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
