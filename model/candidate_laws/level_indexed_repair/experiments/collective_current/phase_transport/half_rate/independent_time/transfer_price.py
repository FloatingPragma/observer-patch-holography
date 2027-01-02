"""Test the transferred price and time unit at Y, including withheld vacancies."""

from collections import Counter
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "caught_signal.py"))
P = C["P"]
EXT = C["OUTER"]
match = run_path(str(HERE / "six_receipts.py"))["match"]
EMPTY = HERE / "empty_y.json.gz"


def acquire():
    r = run_path(str(HERE / "passive_run.py"))
    rows = []
    for rev in (False, True):
        base, nodes, units, shifts, _ = r["prepare"](202, rev)
        chart, roles = C["panel"](202, 0)
        y = roles[5]
        for case, (amounts, doors) in enumerate(r["openings"]()):
            hot = r["FULL"]["launch"](
                base,
                nodes,
                units,
                amounts,
                [(d + s) % 3 for d, s in zip(doors, shifts, strict=True)],
            )
            stocks = hot.a.stock.copy()
            assert stocks[nodes[y]] == 1
            stocks[nodes[y]] = 0
            b = type(hot)(replace(hot.a, stock=stocks, mask=0 * hot.a.mask, sources=[]))
            b.advance(limit=56, reverse=rev)
            assert not b.settled
            rows.append([rev, case, [b.words(nodes[w]).tobytes().hex() for w in roles]])
            if case % 24 == 23:
                print(rev, case, flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


def flag(word):
    return "".join(str(int(word[i - 1] < 3)) for i in (6, 10, 16))


def detector(word):
    code = "".join(str(int(word[i - 1] < 3)) for i in (2, 7, 13))
    return {
        "011": "1010",
        "100": "1010",
        "000": "0101",
        "111": "0101",
        "001": "1100",
        "101": "0011",
    }.get(code)


def forecast(code, paid):
    return (
        {"101": "42", "001": "24", "110": "24"}.get(code, "33") * 3
        if paid
        else "333333"
    )


DIGEST = "db1e8662f30ec86df1befc08b0ffc415ea55fcf8235cac4e3474ec440e40eee3"


def clocks(chart, roles, at, reference):
    key = EXT["CLK"]["key"]
    r = EXT["traces"](chart, at, reference)
    assert all(key(r[k], 2) == key(r[5], 2) for k in range(5, 11))
    return C["clock"](chart, roles, reference, 11), [r[k] for k in range(5, 11)]


def read(chart, roles, at, q, cal):
    u, c, x, h, v, y, d, p, s = roles[:9]
    C["check_books"](chart, q)
    same = C["clock"](chart, roles, q, 11) == cal[0]
    r = EXT["traces"](chart, at, q)
    paths = [r.get(k) for k in range(5, 11)] == cal[1]
    jobs = C["marks"](chart, roles, q, 11)[1][4:10]
    assert len(jobs) == 6
    return same, paths, jobs


def prior(chart, roles, q):
    u, c, x, h, v, y, d, p = roles[:8]
    pos = 15
    for a, b in ((y, d), (d, c), (c, u)):
        pos = match(chart, q, a, pos, b) + 1
    return q[u][:pos].count(C["arrivals"](chart, p, u))


def short_reader(ybooks, answers, reverse_priority):
    a, b = ybooks[63], ybooks[54]
    assert answers[63] != answers[54]
    assert [w < 3 for w in a[:15]] == [w < 3 for w in b[:15]]
    assert (a[15] < 3) != (b[15] < 3)
    if not reverse_priority:
        assert a[:15] == b[:15]
    for i, j in combinations(range(16), 2):
        rules = {}
        for page, w in zip(ybooks, answers, strict=True):
            a = page[i] < 3, page[j] < 3
            if rules.setdefault(a, w) != w:
                break
        else:
            raise AssertionError("A two-position issue test suffices")


FOLLOW = "2c25611746af196162c5c301bc2e5c260e23a5697fe5ce8f0857f6894ff97422"


def second_start(raw):
    """Measure the price on opening 2 after selecting it on the earlier books."""
    data = decompress((HERE / "second_start.json.gz").read_bytes())
    assert sha256(data).hexdigest() == FOLLOW
    if "--follow" in sys.argv:
        assert C["acquire"](cases=(2,)) == data
    rows = json.loads(data)
    assert [row[:4] for row in rows] == [
        [lev, rev, pr, 2]
        for lev, rev in ((202, False), (202, True), (5, False))
        for pr in (0, 1)
    ]
    comparisons = {}
    for lev, rev, pr, i, arms in rows:
        chart, roles = C["panel"](lev, pr)
        u, c, x, h, v, y, d, p, s, ox, od, g, j, k, *_ = roles
        panel = raw[f"{lev}/{int(rev)}/{pr}"]
        named = next(row for pos, row in enumerate(P["trials"](panel)) if pos == i)
        ticks = 11 if lev == 202 else 7
        assert len(arms) == 2
        for occupied, (pre, price, probe, end, loss, late) in enumerate(arms):
            before = C["pages"](roles, pre)
            assert before[g] == bytes((1, 2, 0)) * occupied
            assert before[y] == bytes([C["arrivals"](chart, g, y)]) * occupied
            assert sum(map(len, before.values())) == 6 * occupied
            task = C["after"](roles, before, probe)
            assert price == 2 - occupied and sum(map(len, task.values())) == 2
            assert C["issues"](task[y]) == 1
            q = C["after"](roles, before, end)
            for copy in (before, task, q):
                C["check_books"](chart, copy)
            clock = C["clock"](chart, roles, q, ticks)
            pattern, jobs = C["marks"](chart, roles, q, ticks)
            window = pattern[8 : 2 * (ticks - 1)]
            assert window == ("01" if occupied else "10") * (ticks - 5)
            assert jobs[4 : ticks - 1] == "3" * (ticks - 5)
            if lev == 5 and occupied:
                assert pattern[12:14] != "01"
            if not occupied:
                blank, paid_job, blank_loss = clock, task, loss
                restored = C["after"](roles, before, late)
                assert all(restored[w].startswith(q[w]) for w in roles)
            else:
                assert clock == blank and task == paid_job and loss == blank_loss + 1
                assert q == {w: named[w].translate(P["STRIP"]) for w in roles}
                assert all(Counter(restored[w]) == Counter(q[w]) for w in roles)
            comparisons[lev, rev, pr, occupied] = (price, window)
    return comparisons


def check():
    # Get the calibration arm from the earlier actual single pulse, not the new trials.
    reference = {
        key[:3]: (at, q)
        for key, chart, at, q in EXT["load"]()
        if key[3] == "3" and key[0] == 202
    }
    raw = P["load"]()
    assert len(reference) == 4
    print("Opening 2", second_start(raw))
    signals = {}
    tables = {}
    for key, (at, ref) in reference.items():
        lev, rev, pr = key
        chart, roles = C["panel"](lev, pr)
        y = roles[5]
        cal = clocks(chart, roles, at, ref)
        assert read(chart, roles, at, ref, cal) == (True, True, "242424")
        tables[key] = chart, roles, at, cal
        answers = []
        patterns = signals[key] = []
        books = []
        warnings = Counter()
        for named in P["trials"](raw[f"202/{int(rev)}/{int(pr)}"]):
            q = {w: named[w].translate(P["STRIP"]) for w in roles}
            same, path, jobs = read(chart, roles, at, q, cal)
            assert same and path
            warnings[prior(chart, roles, q)] += 1
            assert jobs == forecast(flag(q[y]), True)
            books.append(q[y])
            patterns.append(C["marks"](chart, roles, q, 11)[0][8:20])
            u, p = roles[0], roles[7]
            assert q[u][:13].count(C["arrivals"](chart, p, u)) < 5
            word = {"42": "1100", "24": "0011"}.get(
                forecast(flag(q[y]), True)[:2], "0101" if q[u][7] < 3 else "1010"
            )
            assert patterns[-1] == word * 3
            assert detector(q[u]) == word
            answers.append(jobs)
        assert set(warnings) == {3, 4}
        short_reader(books, answers, pr)
        assert Counter(zip(patterns, answers, strict=True)) == {
            ("10" * 6, "333333"): 37,
            ("01" * 6, "333333"): 54,
            ("0011" * 3, "242424"): 3,
            ("1100" * 3, "424242"): 2,
        }
        assert books[29] == books[93] and len(books[29]) in (726, 848)
        assert (patterns[29], patterns[93]) == ("10" * 6, "01" * 6)
        assert patterns == signals[202, False, False]
        assert Counter(answers) == {"424242": 2, "242424": 3, "333333": 91}
        print(key, "occupied", Counter(answers), "last received P at U", warnings)
    # New vacancies stop after the measuring window. Compare with the old extended controls too.
    old = {
        (rev, i): row[0]
        for lev, rev, pr, i, row in C["archive"](False)
        if lev == 202 and not pr
    }
    data = decompress(EMPTY.read_bytes())
    assert sha256(data).hexdigest() == DIGEST
    if "--repeat" in sys.argv:
        assert acquire() == data
    rows = json.loads(data)
    assert [r[:2] for r in rows] == [
        [rev, i] for rev in (False, True) for i in range(96)
    ]
    for rev in (False, True):
        counts = Counter()
        false_alarms = []
        contrasts = Counter()
        tests = Counter()
        failures = []
        chart, roles, at, cal = tables[202, rev, False]
        for direction, i, words in rows:
            if direction != rev:
                continue
            q = C["pages"](roles, words)
            same, paths, jobs = read(chart, roles, at, q, cal)
            if (rev, i) in old:
                assert same and paths and jobs == "333333"
                end = C["pages"](roles, old[rev, i][3])
                assert all(end[w].startswith(q[w]) for w in roles)
            if same:
                occupied = signals[202, rev, False][i]
                vacancy = C["marks"](chart, roles, q, 11)[0][8:20]
                contrasts[occupied, vacancy] += 1
                tests[detector(q[roles[0]]), vacancy] += 1
            code = flag(q[roles[5]])
            counts[same, paths, jobs] += 1
            if forecast(code, True) != "333333":
                false_alarms.append(i)
                assert jobs == "333333"
            if same and forecast(code, False) != jobs:
                failures.append(i)
        assert counts == {
            (False, False, "333333"): 32,
            (False, True, "333333"): 27,
            (True, True, "333333"): 25,
            (False, True, "333233"): 6,
            (True, True, "333323"): 4,
            (False, True, "233333"): 2,
        }
        print("Clock-matched contrasts", contrasts)
        assert tests == {
            ("1010", "10" * 6): 16,
            ("0101", "01" * 6): 7,
            ("0101", "010101010010"): 4,
            (None, "10" * 6): 2,
        }
        assert contrasts == {
            ("10" * 6, "10" * 6): 2,
            ("01" * 6, "01" * 6): 7,
            ("01" * 6, "10" * 6): 11,
            ("01" * 6, "01" * 4 + "0010"): 4,
            ("0011" * 3, "10" * 6): 3,
            ("1100" * 3, "10" * 6): 2,
        }
        assert failures == [38, 78, 86, 93]
        assert len(false_alarms) == 9
        print(rev, "vacancies", counts, "gate alone would add", false_alarms)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] not in ([], ["--repeat"], ["--follow"]):
        raise SystemExit("Use --repeat for the vacancies or --follow for opening 2")
    check()
