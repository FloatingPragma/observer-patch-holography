"""What reaches the two readers when opposite changes enter a repeating region?"""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
DIGEST = "5aa4a34828fec8caec7aa2f61ffc9d029cbf5171b405a35b26c9ba1bea4d890d"
EXTENT = "4ecc81623e9b8947c8232633ccdb019490546b46728cf70ef7f5c00a82fff265"
moving = run_path(str(HERE / "moving.py"))
near = moving["routes"]["calc"]["lift"]["neighbours"]
# First door and count at the first departure on each lane.
PATCH = {
    (1, 2): (0, 1), (2, 1): (2, 3), (0, 0): (1, 1),
    (0, 1): (1, 2), (2, -1): (1, 2), (1, -3): (0, 2),
    (2, 2): (2, 2), (1, 3): (2, 1), (0, -2): (2, 1),
}
LEFT = (((-5, -1), (-4, -1), (-3, 0), 1),
        ((-4, 1), (-3, 1), (-3, 0), 1))
RIGHT = (((5, 1), (4, 0), (3, 0), -1),
         ((7, -1), (6, -2), (5, -2), -1))
PANEL = (((3, 0), (2, 1), (-1, -2), (0, 0), (2, 4)),
         ((2, -1), (1, 0), (0, -2), (-1, -1), (0, 1), (1, 3)))


def lane(x):
    return sum(x) % 3


def ordinary(x, t):
    assert lane(x) == t % 2
    h, k = PATCH.get(x, moving["TABLE"][lane(x)][x[1] % 6])
    return (h, k) if t % 4 < 2 else ((h + k) % 3, 3 - k)


def advance(row, t):
    result = Counter()
    for x, count in row.items():
        h, k = ordinary(x, t)
        for i in range(min(count, 0), max(count, 0)):
            result[near(x)[(h + k + i) % 3]] += 1 if count > 0 else -1
    return Counter({x: n for x, n in result.items() if n})


def frame(j, bit):
    line = {(1, -1): min(j, 2), (0, 0): max(j - 2, 0), (2, 4): bit}
    rows = [Counter({x: n for x, n in line.items() if n})]
    for t in range(4):
        rows.append(advance(rows[-1], t))
    assert rows[-1] == rows[0]
    return rows[:4]


def challenge(j, bit, left, right, stop=24):
    fixed = frame(j, bit)
    rows = [row.copy() for row in (fixed[2], fixed[3], fixed[0])]
    for launch, index in ((LEFT, left), (RIGHT, right)):
        if index:
            *positions, sign = launch[index - 1]
            for row, x in zip(rows, positions, strict=True):
                row[x] += sign
    assert advance(rows[0], -2) == rows[1] and advance(rows[1], -1) == rows[2]
    for t in range(stop):
        rows.append(advance(rows[-1], t))
    return rows


def departure(rows, x, t):
    h, n = ordinary(x, t)
    previous = rows[t][x]
    width = n + rows[t + 2][x] - previous
    assert 0 <= width <= 3
    return (h + previous) % 3, width


def setting(j, bit, left, right):
    high = j == 4 and bool(left)
    final = j + (1 if left and not high else 0) - bool(right)
    return final, int(bit or high), bool(bit and high)


def predicted_word(rows, x, stop):
    word = []
    for t in range(stop):
        if t % 2 == lane(x):
            h, n = departure(rows, x, t)
            word.extend((h + i) % 3 for i in range(n))
        else:
            for i, payer in enumerate(near(x)):
                h, n = departure(rows, payer, t)
                if (i - h) % 3 < n:
                    word.append(i + 3)
    return tuple(word)


def certification():
    """Check all ordinary balances and the finite repeats used for the infinite guide."""
    check = set(PATCH).union(*(near(x) for x in PATCH))
    for t in range(4):
        for x in check | {((t + 1) % 2 - k, k) for k in range(6)}:
            if lane(x) == t % 2:
                continue
            paid = 0
            for i, payer in enumerate(near(x)):
                h, n = ordinary(payer, t)
                paid += (i - h) % 3 < n
            assert paid == ordinary(x, t + 1)[1]

    for test in product(range(5), range(2), range(3), range(3)):
        rows = challenge(*test, stop=32)
        j, bit, escapes = setting(*test)
        final = frame(j, bit)
        for t in range(32):
            for x in rows[t].keys() | rows[t + 2].keys():
                departure(rows, x, t)
            if t >= 12:
                target = final[t % 4].copy()
                if escapes:
                    paths = ((3, 3), (3, 4), (4, 5), (5, 5),
                             (6, 6), (6, 7), (7, 8), (8, 8),
                             (8, 7), (7, 6), (8, 7), (9, 7))
                    index = t - 12 if t < 16 else 4 + (t - 16) % 8
                    x, y = paths[index]
                    target[x + 3 * max(0, (t - 16) // 8), y] += 1
                assert rows[t + 2] == target


def dial(word, skip):
    """Report the payer set immediately preceding one issue through each door."""
    cells = {}
    pending = 0
    for side in word:
        if side >= 3:
            pending |= 1 << (side - 3)
        elif skip:
            skip -= 1
            pending = 0
        else:
            assert side not in cells
            cells[side] = pending
            pending = 0
            if len(cells) == 3:
                return tuple(cells[k] for k in range(3))
    return None


def calibration(panel):
    keys = {}
    for j, bit in product(range(-1, 5), range(2)):
        rows = challenge(j, bit, 0, 0, 12)
        response = tuple(dial(predicted_word(rows, x, 12), 4) for x in panel)
        assert None not in response and response not in keys
        keys[response] = j, bit
    return keys


def predict(panel, keys, books):
    response = tuple(dial(books[x], 12) for x in panel)
    return keys.get(response, "missing" if None in response else "unknown")


def exit_reading(word, second):
    groups = list(moving["read"]["groups"](word))
    k = 6 if second else 5
    if len(groups) <= k:
        return "missing"
    signals = {"01": False, "012": True} if second else {"0": False, "02": True}
    return signals.get(groups[k], "unknown")


def early(books):
    """The six odd readers give the initial two readings and both incident signs."""
    a, b, c, d, e, f = [list(moving["read"]["groups"](books[x]))[:4] for x in PANEL[1]]
    main = {("2", "0", "01"): 0, ("1", "0", "01"): 1, ("1", "2", "01"): 2,
            ("1", "2", "02"): 3, ("01", "2", "02"): 4}[b[0], c[0], d[0]]
    side = {"0": 0, "2": 1}[f[0]]
    up = {"2": False, "12": False, "02": True, "012": True}[e[3]]
    down = {"01": False, "0": True}[a[2]]
    return main, side, up, down


def local(run, test, words, cuts):
    level, rot, desc = test[:3]
    ids = run["probe"]["rim"](level, rot, 6)
    _, _, offset = run["model"]["lab"]["chart"](level, rot)
    books, bounded = {}, {}
    sites = run["SITES"] + (((2, 2),) if len(words) > len(run["SITES"]) else ())
    for x, word, cut in zip(sites, words, cuts, strict=True):
        h = ids[x] // 2
        data = bytes(v % 8 for v in bytes.fromhex(word))
        books[x] = tuple(moving["read"]["decode"](h, offset[h], desc, data.hex()))
        bounded[x] = books[x][:cut]
    return books, bounded


def audit():
    run = run_path(str(HERE / "storage_run.py"))
    raw = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    keys = [calibration(panel) for panel in PANEL]
    endings = {}
    seen = {}
    for entry, test in zip(json.loads(raw), run["trials"](), strict=True):
        design, (words, cuts, total, final, digest), other = entry
        assert tuple(design) == test
        level, rot, desc, mode, j, bit, left, right = test
        if level == 5:
            assert other == [total, final, digest]
        for k, (paid, rest, stamp) in enumerate(((total, final, digest), other)):
            assert len(bytes.fromhex(stamp)) == len(bytes.fromhex(rest)) == 32
            if mode == 3:
                work = paid + 2 * (j + bit + bool(left) - bool(right))
                assert endings.setdefault((level, rot, k), (work, rest)) == (work, rest)

        books, bounded = local(run, test, words, cuts)
        answers = [predict(panel, key, books) for panel, key in zip(PANEL, keys, strict=True)]
        exits = [exit_reading(books[x], i) for i, x in enumerate(run["EXITS"])]
        if mode < 3:
            stats[level, "removed", mode, "same"] += answers == [(0, 0)] * 2
            stats[level, "removed", mode, "both"] += answers[0] == answers[1] and isinstance(answers[0], tuple)
            continue

        trial = j, bit, left, right
        if trial not in seen:
            seen[trial] = challenge(*trial)
        rows = seen[trial]
        for x, word in bounded.items():
            stop = (15 if level == 5 else 26) - (6 if x in run["EXITS"] else 4)
            expected = predicted_word(rows, x, stop)
            assert normalized(word) == expected, (test, x)
            stats[level, "prefixes"] += 1
        if level == 202:
            for panel, key, result in zip(PANEL, keys, answers, strict=True):
                assert predict(panel, key, bounded) == result
            for i, x in enumerate(run["EXITS"]):
                assert exit_reading(bounded[x], i) == exits[i]
        arrival = early(bounded)
        assert arrival == (j, bit, bool(left), bool(right))
        stats[level, "early"] += 1
        end, flag, escapes = setting(*arrival)
        for k, result in enumerate(answers + exits):
            target = (end, flag) if k < 2 else escapes
            if result in ("missing", "unknown"):
                outcome = result
            else:
                outcome = "right" if result == target else "wrong"
            stats[level, k, outcome] += 1
        stats[level, "agree"] += answers[0] == answers[1] and isinstance(answers[0], tuple)
        stats[level, "escape"] += escapes
    return stats


def normalized(word):
    return tuple(i for outgoing, group in groupby(word, key=lambda x: x < 3)
                 for i in (list(group) if outgoing else sorted(group)))


def ticket(word, value, ordinal):
    """Receipt credit at a numbered issue or intake on one directed contact."""
    credit = 0
    for side in word:
        credit += side >= 3
        if side == value:
            ordinal -= 1
            if ordinal == 0:
                return credit
    raise ValueError("unmatched payment")


def study():
    run = run_path(str(HERE / "storage_run.py"))
    raw = gzip.decompress((HERE / "extent.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == EXTENT
    source = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(source).hexdigest() == DIGEST
    original = json.loads(source)
    small = {}
    reference = {tuple(test): first for test, first, _ in original if test[0] == 5}
    keys = [calibration(panel) for panel in PANEL]
    stats = Counter()
    for entry, (radius, test) in zip(json.loads(raw), run["comparisons"](), strict=True):
        size, design, first, checks = entry
        assert tuple(design) == test and size == radius
        level = test[0]
        if level == 5:
            assert reference[test] == [first[0][:-1], first[1][:-1], *first[2:]]
            assert checks == first[2:]
        words, cuts = first[:2]
        books, bounded = local(run, test, words, cuts)
        j, bit, left, right = test[4:]
        incoming = early(bounded)
        assert incoming == (j, bit, bool(left), bool(right))
        n, b, escapes = setting(*incoming)
        answers = [predict(panel, key, books) for panel, key in zip(PANEL, keys, strict=True)]
        stats[level, size, "both"] += answers == [(n, b)] * 2
        if size == 15:
            reports = tuple(normalized(w) for w in books.values())
            if level == 5:
                small[test[2:]] = reports
            else:
                assert small.pop(test[2:]) == reports
                stats["same books"] += len(books)
        if size == 21 and n == -1:
            assert answers == [(-1, bit), "unknown"]
            assert dial(books[2, -1], 12) == (4, 0, 1)
            assert dial(predicted_word(challenge(-1, bit, 0, 0), (2, -1), 12), 4) == (6, 0, 1)
            stats["short"] += 1
        for i, x in enumerate(run["EXITS"]):
            stats[level, size, "exit", i] += exit_reading(books[x], i) == escapes

        def group(x, k):
            return list(moving["read"]["groups"](books[x]))[k - 1]

        stats[level, size, "prior"] += (group((1, 3), 5) == "12") == escapes
        stats[level, size, "sender"] += group((2, 2), 6) == ("02" if escapes else "2")
        if escapes:
            a = ticket(books[2, 2], 2, 4)
            receiver = ticket(books[3, 3], 5, 4)
            stats[level, size, "ticket", a, receiver] += 1
    assert not small
    return stats


def panel_reports(books, skips):
    return tuple(tuple(dial(books[x], skip) for x in panel)
                 for panel, skip in zip(PANEL, skips, strict=True))


def advance_tables():
    """Enumerate the two earlier readings on the repeating preparation."""
    tables = {}, {}
    for test in product(range(5), range(2), range(3), range(3)):
        rows = challenge(*test, stop=18)
        books = {x: predicted_word(rows, x, 18) for panel in PANEL for x in panel}
        result = setting(*test)
        for i, key in enumerate(panel_reports(books, (7, 5))):
            assert None not in key
            target = result[:2 + i]
            previous = tables[i].setdefault(key, target)
            assert previous == target
    return tables


def forecast(tables, books):
    five, six = panel_reports(books, (7, 5))
    return tables[0].get(five), tables[1].get(six)


def retrospective():
    """Group late reports separately for each level, orientation and priority."""
    run = run_path(str(HERE / "storage_run.py"))
    tables = advance_tables()
    groups, stats = {}, Counter()
    for name in ("storage", "extent"):
        raw = gzip.decompress((HERE / f"{name}.json.gz").read_bytes())
        assert sha256(raw).hexdigest() == (DIGEST if name == "storage" else EXTENT)
        for entry in json.loads(raw):
            test, first, _ = entry[-3:]
            level, rot, desc, mode = test[:4]
            size = entry[0] if name == "extent" else (15 if level == 5 else 26)
            if name == "extent" and level == 5:
                continue  # The same 180 settings already occur in storage.
            books, _ = local(run, test, *first[:2])
            five, six = forecast(tables, books)
            if mode != 3:
                stats["control", mode, five is not None, six is not None] += 1
                continue
            target = setting(*test[4:])
            stats[level, size, "both"] += five == target[:2] and six == target
            if size == 15:
                counts = groups.setdefault((level, rot, desc), {})
                key = panel_reports(books, (12, 12))
                counts.setdefault(key, Counter())[target[:2]] += 1
    return stats, groups


def timing():
    """Compare the fixed early predictions with fresh local books."""
    run = run_path(str(HERE / "storage_run.py"))
    raw = gzip.decompress((HERE / "timing.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "493f7d81356c62643e25b6b9c4d091600ecd658f3f735ec8fc9fba4cb9028950"
    tables = advance_tables()
    stats = Counter()
    for entry, (radius, test) in zip(json.loads(raw), run["comparisons"](True), strict=True):
        size, design, first, checks = entry
        assert tuple(design) == test and size == radius
        level = test[0]
        if level == 5:
            assert checks == first[2:]
        books, _ = local(run, test, *first[:2])
        five, six = forecast(tables, books)
        target = setting(*test[4:])
        near_exit = exit_reading(books[3, 3], False)
        for name, result, expected in (("five", five, target[:2]), ("six", six, target),
                                       ("exit", near_exit, target[2])):
            if result in (None, "missing", "unknown"):
                outcome = "unknown"
            else:
                outcome = "right" if result == expected else "wrong"
            stats[level, size, name, outcome] += 1
        stats[level, size, "both"] += five == target[:2] and six == target
        stats[level, size, "exit agreement"] += six is not None and six[2] == near_exit
    return stats


if __name__ == "__main__":
    certification()
    print(audit())
    print(study())
    counts, ties = retrospective()
    print(counts)
    for k, cases in ties.items():
        print(k, len(cases), [c for c in cases.values() if len(c) > 1])
    print(timing())
