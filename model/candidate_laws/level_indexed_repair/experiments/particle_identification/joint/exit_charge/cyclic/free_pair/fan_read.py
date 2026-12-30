"""Reconstruct the six-exit surveys from both panels, without the native engine."""

from collections import Counter
import gzip
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
fan = run_path(str(HERE / "fan.py"))
pair = run_path(str(HERE / "read.py"))
ANCHORS = fan["ANCHORS"]
ROWS = fan["preparations"]()
FIVE, EIGHT = fan["FIVE"], fan["EIGHT"]
MENU = fan["MENU"]
WORDS = ("001101", "000000", "000100", "001001", "101001",
         "001010", "010011", "000001", "001000", "010000", "000011", "001100", "010100")


def read_panel(prefixes):
    return "".join("1" if pair["coincidence"](row) else "0" for row in prefixes)


def unpack(columns, count):
    for col in columns:
        assert isinstance(col, str) or (isinstance(col, list) and len(col) == count)
    return zip(*([bytes.fromhex(c)] * count if isinstance(c, str) else
                 list(map(bytes.fromhex, c)) for c in columns), strict=True)


def replay_lab(r, lab, h, extra, reverse):
    src, wires, _, ends = lab
    hands = wires.copy()
    turns = [1 + (i == extra) for i in range(6)]
    grants = []
    for i, u in enumerate(src):
        k = (r[u].index(src[i-1]) + int(h[i])) % 3
        hands[u] = r[u][k]
        grants.append(3*turns[i] - turns[i-1] - turns[(i+1) % 6])
    filled = ends[:6] + (() if extra == -1 else (ends[6 + extra],))
    books = pair["replay"](r, hands, src, grants, ends, reverse, filled=filled)
    for i, u in enumerate(src):
        issues = [b for b in books[u] if b < 3]
        assert len(issues) == 3*turns[i]
        assert (issues[-1] + 1) % 3 == r[u].index(hands[u])
    assert sum(map(len, books.values())) == 2*(304 + 4*(extra != -1))
    return books


def audit(level, data):
    r = {int(k): row for k, row in data["roster"].items()}
    assert len(r) == len(data["roster"])
    labs = [fan["mount"](r.__getitem__, *a) for a in ANCHORS[level]]
    sites = [u for src, wires, _, ends in labs for u in (*src, *wires, *ends)]
    assert set(r) == set(sites) and len(r) == len(set(u // 2 for u in sites)) == len(sites)
    addresses = sorted(r)
    for u, row in r.items():
        assert len(row) == 3
        for v in row:
            if v is not None:
                assert v % 2 != u % 2
                if v in r:
                    assert u in r[v]
    layout = dict(fan["trials"](level))
    assert set(layout) == set(data["cases"])
    reports = {}
    for tag, rows in layout.items():
        assert len(rows) == 320 and len(data["cases"][tag]) == 2
        for reverse, columns in enumerate(data["cases"][tag]):
            assert len(columns) == len(addresses)
            # Counts by sender and payee agree across the entire block.
            for c in columns:
                if isinstance(c, list):
                    assert len({bytes(sorted(bytes.fromhex(b))) for b in c}) == 1
            readings = []
            for assignment, column in zip(rows, unpack(columns, len(rows)), strict=True):
                books = {u: b for u, b in zip(addresses, column) if b}
                observed = []
                for lab, (h, extra) in zip(labs, assignment, strict=True):
                    panels = lab[2]
                    assert set(panels[0]).isdisjoint(panels[1])
                    assert all(len(books[u]) == 4 for p in panels for u in p)
                    a, b = [read_panel([[i >= 3 for i in books[u][:2]] for u in p])
                            for p in panels]
                    assert a == b
                    observed.append(a)
                readings.append(tuple(observed))
                expected = {}
                for lab, (h, extra) in zip(labs, assignment):
                    expected.update(replay_lab(r, lab, h, extra, bool(reverse)))
                assert books == expected
            if reverse:
                assert readings == reports[tag]
            else:
                reports[tag] = readings
    return reports


def optimum(calibration):
    # Reindex runs by the shift of the matched preparation. The 42 choices
    # are all measured, including choices excluded from the final decoder.
    tables = []
    for i in range(-1, 6):
        for k in range(6):
            tables.append([calibration[h[k:] + h[:k], i] for h in ROWS])
    assert len(set(zip(*tables[:6]))) == 299
    answers = []
    for n in range(1, 5):
        # The first setting may have zero shift: subtract its shift from
        # every setting, which merely permutes the recurrent rows.
        answers.append(max(
            len(set(zip(tables[j], *(tables[t] for t in rest))))
            for j in range(0, 42, 6)
            for rest in combinations(range(j+1, 42), n-1)
        ))
    assert answers == [24, 202, 300, 317]
    return answers


def check():
    data = json.loads(gzip.decompress((HERE / "fan.json.gz").read_bytes()))
    assert set(data) == set(map(str, ANCHORS))
    assert len(ROWS) == len(set(ROWS)) == 320
    survey = audit(3, data["3"])
    calibration = {(h, i): survey[f"survey{i}"][j][0]
                   for i in range(-1, 6) for j, h in enumerate(ROWS)}
    ordinary = {h: calibration[h, -1] for h in ROWS}
    counts = Counter(ordinary.values())
    assert len(counts) == 21 and min(counts.values()) == 4
    assert tuple(ordinary[h] for h in FIVE + EIGHT) == WORDS
    print("Level 3 ordinary counts", [counts[s] for s in WORDS], flush=True)
    print("Best fixed menus up to four", optimum(calibration), flush=True)
    index = {tuple(calibration[h[k:] + h[:k], i] for k, i in MENU): h for h in ROWS}
    assert len(index) == 320
    triples = list(product(FIVE, EIGHT, EIGHT))
    frame = {tuple(ordinary[h] for h in t): t for t in triples}
    assert len(frame) == 320
    for level in (4, 5, 202):
        observed = audit(level, data[str(level)])
        raw = [a + b for a, b in zip(observed["survey0"], observed["survey1"])]
        assert [index[v[:5]] for v in raw] == ROWS
        assert [v[5] for v in raw] == [ordinary[h[4:] + h[:4]] for h in ROWS]
        assert [frame[v] for v in observed["frames"]] == triples
        print(level, "both panels identify all openings and all enrolled triples", flush=True)
    return ordinary


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
