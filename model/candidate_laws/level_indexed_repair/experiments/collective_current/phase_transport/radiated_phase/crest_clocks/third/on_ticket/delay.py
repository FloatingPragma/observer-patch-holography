"""Identify the reply phase split using the original direction books."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "common.py"))
F, R, P = LAB["F"], LAB["R"], LAB["P"]


def pins(ev, words):
    # The marker reader supplies only the endpoints and integer tick numbers.
    # Inspect the unmarked contact before using a reply phase.
    dates = LAB["anchors"](ev, 2)
    assert len(dates) in (4, 8)
    issues, receipts, pending = {}, {}, {}
    for (u, i), date in dates.items():
        w = words[u]
        n, phase = divmod(date, 8)
        tick = -P if u == F else -F
        assert w[:i+1].count(tick) == n
        assert n > 0 and tick in w[i+1:]
        assert (u, w[i]) == {2: (F, R), 4: (R, -F), 5: (R, F), 7: (F, -R)}[phase]
        if phase == 5:
            start = max(k for k in range(i) if w[k] == -F)
            flag = int(F in w[start+1:i])
            issues[w[:i+1].count(F)] = (i, n, flag)
        if phase == 7:
            receipts[w[:i+1].count(-R)] = (i, n)
        pending[u, i] = (n, phase, 0)
    assert receipts.keys() == issues.keys() and 4*len(issues) == len(dates)
    for k, (i, n, flag) in issues.items():
        j, m = receipts[k]
        assert n == m
        pending[R, i] = (n, 5, flag)
        pending[F, j] = (n, 7, flag)
    return pending


def buyer_loops(words, shared):
    """Match the two ordinary buyer payments in each double-reply period."""
    buyer = 62832
    f, b = words[F], words[buyer]
    marks, replies = {}, defaultdict(list)
    for event, (n, phase, flag) in shared.items():
        # Reference dates in fortieths of an F period, converted to eighths.
        offset = {2: 15, 4: 20, 5: 21, 7: 26}[phase] + 13*flag
        marks[event] = 8*n + LAB["Q"](offset, 5)
        if phase == 7:
            replies[n].append(event[1])

    def match(i):
        ordinal = f[:i+1].count(f[i])
        return [j for j, v in enumerate(b) if v == (-F if f[i] == buyer else F)][ordinal-1]

    loops = Counter()
    for n, events in replies.items():
        if len(events) == 1:
            continue
        first, second = sorted(events)
        send = f.index(buyer, first)
        hear = f.index(-buyer, send)
        receive, reply = match(send), match(hear)
        assert first < send < second and receive < reply
        assert hear < f.index(-P, second)
        inside = hear < second
        loops[inside] += 1
        back = 33 if inside else LAB["Q"](69, 2)
        for event, offset in (((F, send), 27), ((buyer, receive), 32),
                              ((buyer, reply), back), ((F, hear), back+5)):
            assert event not in marks
            marks[event] = 8*n + LAB["Q"](offset, 5)
    assert LAB["C"]["precedences"](words, {F: P, R: F}, marks)[1] > 0
    return loops


def joint(records):
    shared, owners = {}, defaultdict(set)
    words = None
    counts = Counter()
    for wait, (row, books) in records.items():
        ev = LAB["decode"](row, books)
        if words is None:
            words = LAB["directions"](ev)
        assert words == LAB["directions"](ev)
        for key, stamp in pins(ev, words).items():
            assert shared.setdefault(key, stamp) == stamp
            if stamp[1] == 5:
                owners[key[1]+1].add(wait)
                counts[stamp[2]] += 1

    # In sixteenths, F issues at 4 and R receives at 8. The first R
    # issue is at 10 and reaches F at 12. Test the next issue on each
    # side of 12. The chronology reader expects dates in eighths.
    for shift in (1, 3):
        marks = {}
        for key, (n, phase, flag) in shared.items():
            offset = {2: 4, 4: 8, 5: 10, 7: 12}[phase] + shift*flag
            marks[key] = 8*n + LAB["Q"](offset, 2)
        slack = LAB["C"]["precedences"](words, {F: P, R: F}, marks)[1]
        assert slack > 0
    reports = {i: (shared[R, i-1][0], waits) for i, waits in owners.items()}
    return counts, reports, buyer_loops(words, shared)


def check():
    for name, size, expected in (("survey", 8, (22, 2)), ("transfer", 36, (186, 22))):
        records = LAB["load"](HERE / (name + ".json.gz"))
        groups = defaultdict(dict)
        for key, row in records.items():
            if key.endswith("/plain") or "/blank/" in key:
                continue
            base, wait = key.rsplit("/", 1)
            books = row["cuts"]["zero"] if name == "survey" else row["books"]
            stations = {62737, 62739, 62741, 62742, 62744, 62746, 62748, 62751,
                        62832, 62834, 63112, 64132, 64146, 64157, 64158}
            if name == "survey":
                stations.update((62793, 62839))
            assert set(map(int, books)) == stations
            groups[base][wait] = row, books
        assert len(groups) == size
        seen, tally, loops = {}, Counter(), Counter()
        for base, group in groups.items():
            assert len(group) == (2 if name == "survey" else 4)
            counts, seen[base], found = joint(group)
            loops.update(found)
            tally.update(counts)
        assert (tally[0], tally[1]) == expected
        assert (loops[True], loops[False]) == ((0, 2) if name == "survey" else (10, 12))
        print(name, "buyer returns before and after the second reply", loops[True], loops[False])
        print(name, size, "underlying records, first and later replies", expected)
        if name == "transfer":
            for rev in (0, 1):
                a, b = seen[f"48/{rev}/2/three"], seen[f"60/{rev}/6/three"]
                assert a[52] == (9, {"prompt"}) and a[57] == (9, {"period"})
                assert a[64] == (11, {"prompt", "third"})
                assert b[94] == (16, {"period"}) and b[99] == (16, {"third"})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
