"""Rebuild the local event orders, including the source's first paid receipt."""

from collections import Counter
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
CHART, SINK, load = (R[k] for k in ("CHART", "SINK", "load"))
CONTROL = (
    HERE.parents[6]
    / "source_motion/approach/guide_control/after_source/radial_control/two_job_clocks/local_probe/observer_clock"
)
GRAPH = run_path(str(CONTROL / "read.py"))
D = 276


def graph(words):
    edges = {
        str(h): {"doors": ports[0], "incoming": ports[1]} for h, ports in CHART.items()
    }
    return GRAPH["history"]({"prior": dict.fromkeys(words, ""), "words": words}, edges)


def uniform_transit(parents, pages, caller):
    """Construct identical positive transit times with all caller credit dates fixed."""
    ticket = {}
    for n, pred in parents.items():
        cross = [p for p in pred if p[0] != n[0]]
        assert len(cross) <= 1
        ticket[n] = cross[0] if cross else n
    previous = {x: set() for x in ticket.values()}
    for n, pred in parents.items():
        for p in pred:
            if ticket[n] != ticket[p]:
                previous[ticket[n]].add(ticket[p])
    line = list(TopologicalSorter(previous).static_order())
    ordinal = {n: k for k, n in enumerate(line, 1)}
    marks = [
        ordinal[ticket[caller, i]]
        for i, w in enumerate(pages.get(caller, b""), 1)
        if w % 8 >= 3
    ]
    assert marks == sorted(set(marks))
    # Interpolate distinct ticket dates in order between consecutive caller
    # marks, spaced by one. Every gap is at least 1/(len(line)+1).
    # Place every issue epsilon before its ticket date, every receipt on it.
    # Any 0 < epsilon < 1/(len(line)+1) preserves all local successions.


def first(events, incoming, bit):
    return next(
        (j for j, v in enumerate(events, 1) if (v % 8 >= 3) == incoming and v & bit),
        None,
    )


def reading(book, caller):
    parents, pages = graph(book["words"])
    uniform_transit(parents, pages, caller)
    order = GRAPH["project"]
    bits = [(h, 16 << k) for k, h in enumerate(book["mirrors"])]
    d_receipt = first(pages.get(D, b""), True, 255)
    if d_receipt:
        past, future = order(parents, [(D, d_receipt)])
    result = []
    marks = [(caller, i) for i, v in enumerate(pages.get(caller, b""), 1) if v % 8 >= 3]
    low, high = order(parents, marks)
    for h, b in bits:
        back = first(pages.get(caller, b""), True, b)
        if not back:
            result.append(None)
            continue
        hear = first(pages[h], True, 8)
        reply = first(pages[h], False, b)
        assert hear is not None and hear < reply
        node = (caller, back)
        k = low[node]
        assert high[node] == k
        status = (
            "untouched"
            if d_receipt is None
            else "after-first-receipt"
            if node in past
            else "before"
            if node in future
            else "unordered"
        )
        result.append(
            (
                k,
                status,
                (low.get((h, hear), 0), high[(h, hear)]),
                (low.get((h, reply), 0), high[(h, reply)]),
            )
        )
    return result


def gate_rows():
    scan = load(HERE / "reciprocal.json.gz")
    for key, book in load(HERE / "late_gate.json.gz").items():
        donor, units, q, step, caller, gate = map(int, key.split("/"))
        raw = scan["/".join(key.split("/")[:-1])]
        _, _, _, trains = R["walk"](raw, q, None if units else D)
        lengths = Counter()
        for path in trains[:gate]:
            for a, b in path:
                lengths[a] += 1
                if b != SINK:
                    lengths[b] += 1
        words = {}
        for hs in set(raw["words"]) | set(book["words"]):
            h = int(hs)
            before = lengths[h]
            paid = bytes.fromhex(book["words"].get(hs, ""))
            known = bytes.fromhex(raw["words"].get(hs, ""))
            keep = bytes(v & 199 for v in range(256))
            assert paid[:before].translate(keep) == known[:before].translate(keep)
            if before < len(paid):
                words[hs] = paid[before:].hex()
        back = reading(dict(book, words=words), caller)
        expected = (
            ([7, 7] if units else [7, 4])
            if caller == 428
            else ([1, 2] if units else [1, 1])
        )
        assert [r[0] for r in back[:2]] == expected
        for mark, (_, _, heard, reply) in zip(expected, back, strict=True):
            assert heard == reply == (mark - 1, mark)
        print("single carrier", key, expected)


def direct_rows(books):
    direct = load(HERE / "direct.json.gz")
    blank, paid = direct["bids"]
    assert blank == "" and bytes.fromhex(paid)[0] % 8 < 3
    assert len(direct["probes"]) == 2
    for step, book in enumerate(direct["probes"]):
        match = books[f"268/0/440/{step}/447/1"]
        assert book["mirrors"] == match["mirrors"] == [440, 429]
        assert book["start"] == match["start"]
        actual = reading(book, 447)
        assert [r[0] for r in actual] == [2, 5]
        assert all(r[1] == "before" for r in actual)
        assert actual == reading(match, 447)
        tape = bytes.fromhex(book["words"]["447"])
        bare = bytes.fromhex(match["words"]["447"])
        through = next(i for i, v in enumerate(tape, 1) if v % 8 >= 3 and v & 32)
        assert tape[:through] == bare[:through]
        print("direct deposit", step, actual)


def run():
    books = load(HERE / "live.json.gz")
    assert len(books) == 108
    counts = Counter()
    for key, book in books.items():
        donor, units, q, step, caller, dose = map(int, key.split("/"))
        back = reading(book, caller)
        counts[bool(units), all(back)] += 1
        if q == 440 and caller == 447 and dose == 1:
            marks = (2, 1) if units else (2, 5) if step < 2 else (2, None)
            state = "untouched" if units else "before"
            assert book["mirrors"] == (
                [440, 419] if units else [440, 429 if step < 2 else 430]
            )
            for mark, result in zip(marks, back, strict=True):
                if mark is None:
                    assert result is None
                else:
                    assert result == (mark, state, (mark - 1, mark), (mark - 1, mark))
            c = bytes.fromhex(book["words"][str(caller)])
            assert c[0] % 8 < 3 and c[0] & 56 == 8 and c[1] % 8 >= 3
            if step == 0:
                # The free probe makes the same two signed hops as in the
                # untreated science book, with no marked question on either.
                sites = [440, 419, 440] if units else [440, 429, 430]
                for i, h in enumerate(sites[:2]):
                    tape = bytes.fromhex(book["words"][str(h)])
                    issue = tape[i]
                    peer = sites[i + 1]
                    assert (
                        issue % 8 < 3
                        and not issue & 56
                        and CHART[h][0][issue % 8] == peer
                    )
                    other = bytes.fromhex(book["words"][str(peer)])
                    receipt = other[1 if peer == 440 else 0]
                    assert receipt & 56 == 0 and CHART[peer][1][receipt % 8 - 3] == h
            print("source-live single pulse", key, marks, state)
        if q == 440 and caller == 447 and dose > 1 and step == 2:
            print("second landing", key, back)
    print("two answers returned", dict(counts))
    direct_rows(books)
    gate_rows()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
