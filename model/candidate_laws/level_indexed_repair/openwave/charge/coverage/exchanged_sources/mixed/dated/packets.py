"""Enlarge the passive outlet record to every original and clock stamp on each payment."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "packets.json.gz"
DATED = run_path(str(HERE / "read.py"))
MIXED = DATED["MIXED"]


def acquire(rows):
    earlier = run_path(str(HERE.parents[1] / "acquire.py"))
    lab = earlier["LAB"]
    law = HERE.parents[5]
    attempt = run_path(str(law / "openwave/charge_profile/nested/acquire.py"))[
        "mounted"
    ]
    base = lab["native_open"](5007, False)
    assert base.a.bea == 11
    setup = earlier["DESIGN"]["COMMON"]
    base = lab["reserve"](base, setup)
    earlier["run"](base, setup)
    before = earlier["snapshot"](base)
    initial = {
        "credit": base.credit[:38].tolist(),
        "clock": base.known[:38].tolist(),
        "pages": base.page[:38].tolist(),
        "mask": base.mask[:38].tolist(),
    }
    assert set(initial["mask"]) == {31}
    payloads, labels = [], {}
    examples = []
    for word, raw, _marks, _end in rows:
        b = lab["reserve"](base, word)
        traces = [[] for _ in range(6)]
        for source in word:
            lab["advance_reserved"](b, [source], limit=0)
            u = source
            while u < 38:
                v = int(b.near[u, b.hand[u]])
                if u >= 32 or 32 <= v < 38:
                    packet = (*map(int, b.known[u]), *map(int, b.page[u]))
                    if packet not in labels:
                        labels[packet] = len(payloads)
                        payloads.append(packet)
                    for outlet in (u, v):
                        if 32 <= outlet < 38:
                            traces[outlet - 32].append(labels[packet])
                if attempt(b, u) != 0:
                    raise RuntimeError("Ordinary payment failed")
                u = v
        assert earlier["books"](b, before, earlier["snapshot"](b)) == raw
        examples.append(traces)
    return {"opening": initial, "payloads": payloads, "traces": examples}


def check(rows, data):
    initial = data["opening"]
    assert set(initial["mask"]) == {31}
    assert len(data["traces"]) == len(rows) and len(initial["pages"]) == 38
    assert all(len(p) == 12 for p in data["payloads"])
    directions, near, priority = MIXED["MODEL"]["survey"]()
    start = list(directions)
    common = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )["common"]
    MIXED["BASE"]["PREVIOUS"]["check_window"](
        common["prep"], common["grants"], near, priority, start
    )
    groups = defaultdict(list)
    entries = {}
    for row, saved in zip(rows, data["traces"], strict=True):
        word, raw, marks, _end = row
        words = [bytes.fromhex(x) for x in raw]
        hands = start.copy()
        clocks = [x.copy() for x in initial["clock"]]
        pages = [x.copy() for x in initial["pages"]]
        credit = initial["credit"].copy()
        ix = Counter()
        for source in word:
            u = source
            while u < 38:
                sent = words[u][ix[u]]
                v = near[u][hands[u]]
                assert sent % 8 == hands[u] and sent // 8 == 31
                hands[u] = (hands[u] + 1) % 3
                positions = [(u, ix[u])]
                ix[u] += 1
                if v < 38:
                    got = words[v][ix[v]]
                    assert got == 8 * 31 + 3 + priority[v].index(u)
                    positions.append((v, ix[v]))
                    ix[v] += 1
                for outlet, index in positions:
                    if outlet >= 32:
                        assert (
                            data["payloads"][saved[outlet - 32][index]]
                            == clocks[u] + pages[u]
                        )
                if v < 38:
                    credit[v] += 1
                    clocks[v] = list(map(max, zip(clocks[u], clocks[v])))
                    if v in (0, 11):
                        clocks[v][int(v == 11)] = credit[v]
                    pages[v] = [
                        own or incoming for own, incoming in zip(pages[v], pages[u])
                    ]
                u = v
        assert all(len(t) == ix[h] for h, t in enumerate(words))
        assert [len(v) for v in saved] == [ix[u] for u in range(32, 38)]
        grants = tuple(tuple(j for v, j in marks if v == u) for u in range(32, 38))
        key = (tuple(words[32:]), grants, tuple(map(tuple, saved)))
        entries[tuple(word)] = key
        if len(word) <= 2:
            groups[key].append(tuple(word))
    dim, classes, sigs = DATED["linear_classes"](groups)
    assert len(groups) == 335 and dim == 7
    assert classes == [list(range(32)), *([u] for u in range(32, 38))]
    certificate = json.loads((HERE / "packet-equalities.json").read_text())
    tree, path = MIXED["equality_chain"](groups)
    assert {"tree": tree, "zeroToOne": path} == certificate
    assert path == [[0, 23, [[1, 0], [1, 23]]], [23, 1, [[23, 1], [23, 23]]]]
    # Equal full outputs force equal measured responses. Each two-pulse
    # program may differ from the sum of its single readings by epsilon.
    error = {0: Fraction(0)}
    for u, v, (left, right) in tree:
        relation = MIXED["relation"](left, right)
        assert relation[u] == -relation[v] != 0
        error[v] = error[u] + Fraction(
            int(len(left) == 2) + int(len(right) == 2), abs(relation[u])
        )
    assert error[1] == 4 and max(error.values()) == error[29] == 6
    a = data["payloads"][entries[4, 0][2][2][4]]
    b = data["payloads"][entries[4, 4][2][2][4]]
    assert a[:2] == [112, 109] and b[:2] == [113, 109] and a[2:] == b[2:]
    return len(groups), dim, classes, sigs, groups, entries


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--acquire", action="store_true")
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__ or args.record and not args.acquire:
        p.error("Enable assertions. Recording requires acquisition.")
    rows = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    if args.acquire:
        data = json.loads(json.dumps(acquire(rows)))
        if args.record:
            with ARCHIVE.open("xb") as out:
                out.write(
                    gzip.compress(
                        json.dumps(data, separators=(",", ":")).encode(), mtime=0
                    )
                )
        assert data == json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    n, d, classes, _, groups, entries = check(
        rows, json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    )
    print(n, "distinct panel readings;", d, "independent additive values.", classes)
    for a, b in [((4, 0), (4, 4)), ((1,), (4,)), ((0, 0, 0), (3, 11, 5))]:
        print(a, b, entries[a] == entries[b])
