"""Audit the paid reporter, the unmarked collisions and the held limits of its information."""

from collections import Counter, defaultdict
from itertools import combinations, pairwise
import gzip, json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "based_read.py"))
S = BASE["S"]
SETUP = {1: (22, 25, 17), 2: (76, 87, 296)}


def load(p):
    with gzip.open(p) as f:
        return json.load(f)


def restore(book, ink):
    flags = bytes.fromhex(ink)
    j = 0
    out = []
    for u, txt in book:
        words = bytearray()
        for a in bytes.fromhex(txt):
            assert a & 32 == 0
            flag = flags[j // 8] >> (j % 8) & 1
            words.append(a | (32 * flag))
            j += 1
        out.append([u, words.hex()])
    assert len(flags) == (j + 7) // 8 and (j % 8 == 0 or flags[-1] >> (j % 8) == 0)
    return out


def first_lap(tapes, chart, arc, start, ink, reporter):
    path = [2 * h + (start ^ (i % 2)) for i, h in enumerate(arc + arc[:1])]
    for i, (u, v) in enumerate(pairwise(path)):
        if u // 2 == reporter:
            ink |= 4
        p = tapes[u][int(i != 0)]
        q = tapes[v][int(v < 2)]
        assert p >> 3 == q >> 3 == ink
        assert p % 8 < 3 and 3 <= q % 8 < 6
        assert chart[u][0][p % 8] == v and chart[v][1][q % 8 - 3] == u
    return path, ink


def prefix(j, tapes, chart, arc, stock):
    # The enrolled paid journal includes the received peer clock and any
    # source-pair page; comparing full dictionaries below retains both.
    t = tapes.get(0, b"")
    end = next((i + 1 for i, w in enumerate(t) if w % 8 >= 3), len(t))
    assert len(j) == end + 1
    assert (
        j[0]["owner"] == ["0", 0] and j[0]["kind"] == "opening" and j[0]["version"] == 0
    )
    assert j[0]["stock"] == stock and j[0]["hand"] == chart[0][0].index(2 * arc[1] + 1)
    credit = 0
    for i, (entry, w) in enumerate(zip(j[1:], t[:end], strict=True), 1):
        side = w % 8
        if side < 3:
            peer = chart[0][0][side]
            kind = "debit"
        else:
            peer = chart[0][1][side - 3]
            kind = "credit"
            credit += 1
        assert (
            entry["kind"] == kind
            and entry["version"] == i
            and entry["previous"] == i - 1
        )
        assert entry["clock"]["credit"] == credit
        assert entry["packetLabels"] == w >> 3 and entry["peer"] == [
            str(peer // 2),
            peer % 2,
        ]


def encoded(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"))


def audit(level):
    original = load(HERE.parent / f"based{level}.json.gz")
    marked = load(HERE / f"level{level}.json.gz")
    survey = S["layout"]["Survey"](level, original["drain"])
    pairs = survey.pairs()
    other = S["twist"](survey, [*pairs[4][0], pairs[5][0][0]])
    charts = {int(u): x for u, x in original["charts"].items()}
    sink = 2 * len(survey.faces)
    bea = charts[0][0][1]
    left, right, reporter = SETUP[level]
    total = seen = 0
    rows = []
    for n, (added, route) in enumerate(survey.based()):
        total += len(survey.defects.intersection(added))
        if not route:
            continue
        alt = (total + sum(other[e] for e in pairwise(route + route[:1]))) % 6
        journals = [[], []]
        for sense, arc in ((1, route), (-1, [0, *route[:0:-1]])):
            key = f"{n}/{sense}"
            row = marked[key]
            old = original["rows"][n]["arms"][f"{sense}/original"]
            for cat, book in enumerate((old, restore(old, row["ink"]))):
                tapes = BASE["bilateral"](book, charts, sink)
                j = row[("before", "after")[cat]]
                prefix(j, tapes, charts, arc, 2)
                assert len(j) == 3 and j[-1]["clock"]["credit"] == 1
                witness = reporter if cat else None
                for start in (0, 1):
                    path, ink = first_lap(
                        tapes, charts, arc, start, 1 << start, witness
                    )
                    if path[-1] == 0:
                        assert j[-1]["packetLabels"] == ink
                        assert j[-1]["latestForeignCredit"] == int(bea in path)
                journals[cat].append(encoded(j))
            if n in (left, right):
                for tag, ctl in row["controls"].items():
                    tapes = BASE["bilateral"](ctl["book"], charts, sink)
                    j = ctl["journal"]
                    prefix(
                        j, tapes, charts, arc, 1 if tag in ("blank", "one_only") else 2
                    )
                    if tag == "blank":
                        assert not tapes and len(j) == 1
                    elif tag == "first_receiver_vacant":
                        assert (
                            len(j) == 2
                            and j[-1]["kind"] == "debit"
                            and sum(map(len, tapes.values())) == 4
                        )
                    elif tag == "one_only":
                        assert 0 not in tapes and len(j) == 1
                        first_lap(tapes, charts, arc, 1, 2, reporter)
                    else:
                        assert tag in ("no_origin_ink", "zero_only")
                        bit = 1 if tag == "zero_only" else 0
                        _, ink = first_lap(tapes, charts, arc, 0, bit, reporter)
                        assert (
                            j[-1]["packetLabels"]
                            == ink
                            == bit | 4 * int(reporter in arc)
                        )
                        if tag == "no_origin_ink":
                            first_lap(tapes, charts, arc, 1, 0, reporter)
            else:
                assert "controls" not in row
        seen += int(reporter in route)
        rows.append((route, total % 6, alt, tuple(journals[0]), tuple(journals[1])))
    assert len(marked) == 2 * len(rows)
    assert seen == {1: 20, 2: 49}[level] and total == 12
    # Re-run the registration from unmarked information only.
    choices = []
    ambiguous = [[], []]
    for i, j in combinations(range(len(rows)), 2):
        x, p, _, plain, marked_j = rows[i]
        y, q, _, same_plain, same_marked = rows[j]
        if p == q:
            continue
        if marked_j == same_marked:
            ambiguous[1].append((i, j))
        if plain != same_plain:
            continue
        ambiguous[0].append((i, j))
        if len(x) != len(y):
            continue
        for arc, other_arc in ((x, y), (y, x)):
            for u in set(arc) - set(other_arc):
                at = arc.index(u)
                choices.append((min(at, len(arc) - at), -i, -j, -u))
    dist, neg_a, neg_b, neg_w = max(choices)
    assert (-neg_a, -neg_b, -neg_w) == (left, right, reporter)
    a, b = rows[left], rows[right]
    assert a[1:3] == (4, 0) and b[1:3] == (0, 0) and a[3] == b[3] and a[4] != b[4]
    assert (left, right) in ambiguous[0] and (left, right) not in ambiguous[1]
    counts = tuple(map(len, ambiguous))
    assert counts == {1: (233, 95), 2: (2906, 1739)}[level]
    collision = {1: (13, 19), 2: (10, 150)}[level]
    assert collision in ambiguous[1] and len(rows[collision[0]][0]) == len(
        rows[collision[1]][0]
    )
    how = []
    for n in (left, right):
        pair = [marked[f"{n}/{s}"]["after"][-1]["packetLabels"] for s in (1, -1)]
        assert pair[0] == pair[1]
        how.append(pair[0])
    return len(rows), seen, len(a[0]), dist, counts, how, [a[1], b[1]], [a[2], b[2]]


def audit_replay(results):
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "paid-contour-reporter" and deck["rows"] == ["OW-01"]
    cells = [[v["value"] for v in frame["values"]] for frame in deck["frames"]]
    one, two = results[1], results[2]

    def show(seq):
        return " / ".join(str(x) for x in seq)

    assert one[6:] == two[6:]
    assert cells[0] == [str(one[2]), str(two[2]), show(one[6])]
    assert cells[1] == [show(one[5]), show(two[5]), str(two[3])]
    assert cells[2] == [
        show((one[1], two[1])),
        show((one[4][1], two[4][1])),
        show(one[7]),
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results = {level: audit(level) for level in (1, 2)}
    audit_replay(results)
    for level, panel in results.items():
        print(level, panel)
