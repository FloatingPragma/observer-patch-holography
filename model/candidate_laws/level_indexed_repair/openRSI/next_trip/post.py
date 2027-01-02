"""Read the native paid messages on the earlier 1522 experiment."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Q = run_path(str(HERE / "reports.py"))
F, R, load = Q["F"], Q["R"], Q["load"]
ENV = Q["FLIGHT"].parent
READERS = (226, 389)
SENDERS = (70, 191, 195)
OUT = HERE / "post.json.gz"
ROUTE = bytes(x & 7 for x in range(256))


def label(h, payer):
    if h == 191:
        return int(payer in (148, 226)) + 2 * int(payer in (226, 236))
    return 2 * int(payer == {70: 97, 195: 240}[h])


def raw(rows):
    return json.dumps(rows, separators=(",", ":")).encode()


def routes(book):
    return {k: bytes.fromhex(v).translate(ROUTE).hex() for k, v in book.items()}


def digest(book):
    return sha256(raw(sorted(routes(book).items()))).hexdigest()


def cases():
    sites, classes, previous, answers = Q["catalogue"]()
    ambiguous = {
        v
        for group in classes.values()
        if len({answers[v] for v in group}) > 1
        for v in group
    }
    assert len(ambiguous) == 44
    return sites, classes, previous, answers, ambiguous


def boundary(sites, sink):
    grants = [h for h in sorted(sites) for u in sites[h]["near"] if u == sink]
    assert Counter(Counter(grants).values()) == {1: 222, 2: 104}
    assert len(grants) == 430
    return grants


def code(sites, local):
    result = 0
    for h in SENDERS:
        result |= label(h, Q["first"](sites, local, h))
    return result


def design():
    from itertools import combinations

    sites, classes, previous, answers, _ = cases()
    codes = {v: code(sites, book) for v, book in previous.items()}
    counts = Counter(codes.values())
    assert counts == {0: 338, 1: 86, 2: 145, 3: 71}
    conflict = []
    extra = []
    total = 0
    for group in classes.values():
        decoder, encoder = {}, {}
        for v in group:
            bit = codes[v]
            value = answers[v]
            assert decoder.setdefault(bit, value) == value
            assert encoder.setdefault(value, bit) == bit
        total += len(decoder)
        for a, b in combinations(group, 2):
            (conflict if answers[a] != answers[b] else extra).append((a, b))
    assert total == 606 and len(conflict) == len(extra) == 50
    # Any two fixed additional workers, even supplying their whole signed
    # books, miss at least one pair requiring different answers.
    masks = set()
    for h in sites:
        s = str(h)
        m = sum(
            1 << i
            for i, (a, b) in enumerate(conflict)
            if previous[a].get(s, "") != previous[b].get(s, "")
        )
        masks.add(m)
    assert len(masks) == 25
    assert all((a | b).bit_count() < 50 for a in masks for b in masks)
    # Each of the three senders is needed by this code.
    for h in SENDERS:
        assert any(
            all(
                Q["first"](sites, previous[a], j) == Q["first"](sites, previous[b], j)
                for j in SENDERS
                if j != h
            )
            for a, b in conflict
        )
    assert max(len({codes[v] for v in group}) for group in classes.values()) == 4
    print("Pretrial codes", dict(counts))
    print("Distinct prior descriptions", len(classes), "with two bits", total)
    return sites, classes, previous, answers, codes


def distances(sites, target):
    todo = [target]
    d = {target: 0}
    for h in todo:
        for j in sites[h]["near"]:
            if j in sites and j not in d:
                d[j] = d[h] + 1
                todo.append(j)
    assert len(d) == 6426
    return tuple(d[h] for h in SENDERS)


def check():
    sites, *_ = design()
    assert [distances(sites, h) for h in READERS] == [(10, 1, 13), (11, 4, 16)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
