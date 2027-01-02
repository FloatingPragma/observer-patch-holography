"""Compare the clock at U through an exterior return, without dating an intake."""

from functools import cache
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "turn_pair.py"))
P = T["P"]
CLK = P["CLOCK"]
OUT = HERE / "outer_payers.json.gz"
MORE = (2020, 2046, 1946)


DIGEST = "6d517772948e5b98f22700135a6a64d3901114aa8d67f20dac85887409528694"
layout = cache(P["layout"])
original_panel = cache(T["archive"])
check_dates = run_path(str(HERE / "calendars.py"))["compare_books"]


def acquire():
    records = []
    for r in (2, 3):
        original = original_panel(r)
        for line in json.loads(T["acquire"](r, extra=MORE)):
            key = tuple(line[:4])
            _, at = layout(key[0], key[2])
            extra = [line[-1].pop(str(at[u])) for u in MORE]
            assert line[4:] == original[key]
            records.append([list(key), extra])
    return json.dumps(records, separators=(",", ":")).encode()


def load():
    original = original_panel(2) | original_panel(3)
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    if "--native" in sys.argv:
        assert acquire() == data
    rows = json.loads(data)
    assert [tuple(key) for key, _ in rows] == list(original)
    for key, added in rows:
        level, rev, flip, plan = key
        chart, at = layout(level, flip)
        books = {int(x): bytes.fromhex(y) for x, y in original[tuple(key)][2].items()}
        for i, book in zip(MORE, added, strict=True):
            assert at[i] not in books
            books[at[i]] = bytes.fromhex(book)
        yield tuple(key), chart, at, books


def route(at):
    p, u, a, b = (at[i] for i in (2045, 2034, 2020, 2046))
    return ((p, u, 0), (a, p, 0), (p, b, 0), (b, p, 0), (p, a, 0), (a, p, 1), (p, u, 1))


def traces(chart, at, books):
    path = route(at)
    events = {}
    for v in (2045, 2020, 2046):
        x = at[v]
        events.update(CLK["passages"](x, chart, books[x], 14))
    out = {}
    for k in range(1, 15):
        try:
            t = CLK["walk"](events, path, k)
        except KeyError:
            continue
        assert [a[0] for a in t] == [-1, 1, 1, 1, 1, 1]
        out[k] = t
    return out


def check(chart, at, books, table, stop):
    path = route(at)
    p, u, _ = path[0]
    times = {}
    for k in range(2, stop + 1):
        assert CLK["key"](table[k], 2) == CLK["key"](table[2], 2)
        t = 48 * k
        for i, (v, w, j) in enumerate(path):
            if i:
                t += 12 * table[k][i - 1][0]
            value = t + chart[w][1].index(v)
            assert times.setdefault((v, w, k + j), value) == value
    if stop < 14:
        assert CLK["key"](table[stop + 1], 2) != CLK["key"](table[2], 2)
    # A first fit and a control with a longer memory used only on P to U.
    shifted = {
        key: t + int(key[:2] == (p, u) and key[2] % 3 == 0) for key, t in times.items()
    }
    check_dates(chart, books, [times, shifted])
    assert {shifted[p, u, k + 2] - shifted[p, u, k] for k in range(5, 10)} == {
        95,
        96,
        97,
    }
    marks = [i for i, q in enumerate(books[u]) if q == 3 + chart[u][1].index(p)]
    jobs = []
    for k in range(5, stop + 1):
        i, j = marks[k - 1], marks[k]
        issued = books[u][i + 1 : j]
        for v in chart[u][0]:
            code = chart[u][0].index(v)
            need = books[u][:j].count(code)
            assert books[v].count(3 + chart[v][1].index(u)) >= need
        jobs.append(str(sum(q < 3 for q in issued)))
    return "".join(jobs)


def summary():
    seen = {}
    outputs = {}
    for key, chart, at, books in load():
        level, rev, flip, plan = key
        stop = 11 if level == 5 else 14
        table = traces(chart, at, books)
        jobs = check(chart, at, books, table, stop)
        traces_used = [table[k] for k in range(2, stop + 1)]
        assert seen.setdefault(key[:3], traces_used) == traces_used
        grp = (
            0
            if plan in ("-", "3a", "4a")
            else 1
            if plan in ("1", "3", "13")
            else 2
            if plan in ("2", "4", "24")
            else 3
        )
        expected = (
            ("3333333", "2423333", "4233333", "3323333")
            if level == 5
            else ("3333333333", "2424242333", "4242424233", "3333333233")
        )
        assert jobs == expected[grp], (key, jobs)
        outputs[key] = jobs
    print(len(outputs), "releases. Repeated exterior paths and ordered dates verified.")
    return outputs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    summary()
