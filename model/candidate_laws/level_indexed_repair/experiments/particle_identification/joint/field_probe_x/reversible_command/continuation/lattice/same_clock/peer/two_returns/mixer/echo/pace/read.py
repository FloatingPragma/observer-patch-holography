"""Read the timestamp at Y and check the matching books at P, F, D and H."""
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ECHO = run_path(str(HERE.parent / "read.py"))
MIX = ECHO["R"]
LINKS = run_path(str(HERE.parents[2] / "clock_budget.py"))["G"]
EQUAL = run_path(str(Path(LINKS["__file__"]).with_name("equal_flights.py")))
HASHES = {
    "extra": "c8b25e493ccd24582c3b9c012ca4c9c06986101eeacba6caa036faa8302fceba",
    "late": "f99bb7807e83f677233b9f0784f54e4afe03a7bcfa7465cc11f41e48a851531e",
    "books": "200928f409bdbc5ed1194d92183f4557facf79122e331259350d5affda7077d1",
    "double": "c2a1443b21514a3096f25acb60cb504065e950478e596b5c4e95f3f3fbfde60a",
}


def archive(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    return json.loads(raw)


def scale(h_book):
    """Use only the intake sizes before successive triples of H issues."""
    parts = h_book.split(MIX["TRIPLE"])
    assert len(parts) > 155
    credit = 0
    table = {}
    for q, intake in enumerate(parts[:155], 1):
        assert intake and all(3 <= c <= 5 for c in intake)
        credit += len(intake)
        if q >= 28:
            table[credit] = q + 1
    return table


def read_y(marks, table):
    """No label for a source, placement, grant, timing or expected answer."""
    return {j: table[m] for j, m in enumerate(marks, 1) if 55 <= m <= 332}


def deposited(sites, chart, books):
    """At F, number the issues to Y. Count receipts from P and D separately."""
    p, _, d, _, _, f, y = sites
    out, inc = chart[f]
    cp, cd, reply = inc.index(p) + 3, inc.index(d) + 3, out.index(y)
    a = b = 0
    paid = []
    for op in books[f]:
        a += op == cp
        b += op == cd
        if op == reply:
            paid.append((a, b))
    return paid


def calibration():
    points = set()
    sizes = Counter()
    for pair in MIX["archive"]("later"), ECHO["archive"]("books"), ECHO["archive"]("double"):
        for lab in pair:
            chart = {int(k): v for k, v in lab["chart"].items()}
            for run in lab["runs"].values():
                books = {int(k): bytes.fromhex(w) for k, w in run["words"].items()}
                paid = deposited(lab["sites"], chart, books)
                data = []
                for (p, d), m in zip(paid, run["marks"][0], strict=True):
                    if 29 <= p <= 92:
                        assert p == d
                        data.append((m, p))
                sizes[len(data)] += 1
                points.update(data)
    assert sizes == {48: 24, 51: 4} and len(points) == 93
    margins = {(m, k): 52 * (m + 10) - 113 * k for m, k in points}
    assert min(margins.values()) == 5 and max(margins.values()) == 108
    assert [margins[x] for x in ((79, 40), (127, 63), (192, 92))] == [108, 5, 108]
    return sum(k * n for k, n in sizes.items())


def score(lab, key, table, echo, *, double=True):
    sites = lab["sites"]
    p, h, d, _, _, f, y = sites
    run = lab["runs"][key]
    marks = run["marks"][0]
    prediction = read_y(marks, table)
    chart = {int(k): v for k, v in lab["chart"].items()}
    kwargs = dict(echo=echo, double=double, echo_budget=112) if echo else {}
    MIX["replay"](lab, chart, key, {}, **kwargs)
    books = {int(u): bytes.fromhex(w) for u, w in run["words"].items()}
    sent, receipts = LINKS["match"](chart, books)
    assert len(marks) == len(receipts[y])
    incoming = {v: u for u, v in sent.items()}
    assert all(incoming[y, i][0] == f for i in receipts[y])
    paid = deposited(sites, chart, books)
    assert len(paid) == len(marks)
    assert prediction.keys() == {j for j, (k, _) in enumerate(paid, 1) if 29 <= k <= 156}
    assert all(paid[j - 1] == (k, k) for j, k in prediction.items())
    assert list(prediction.values()) == sorted(set(prediction.values()))
    later = [j for j, k in prediction.items() if k >= 93]
    expected = 51 if echo == 98 else 48
    assert len(later) == expected and len(prediction) == (99 if echo and double else 96)
    misses = sum(52 * (marks[j - 1] + 10) // 113 != prediction[j] for j in later)
    assert scale(books[h]) == table
    sample = {j: (marks[j - 1], k) for j, k in prediction.items()}
    if echo == 66:
        limits(sample, y)
    return misses, (sites, chart, books, sent, receipts, sample)


def limits(sample, y):
    """Exact extremes for the 99 observed unit slots on each double move."""
    if y == 1727670:
        assert [sample[j] for j in (23, 48, 69, 71, 120)] == [
            (55, 29), (127, 63), (177, 86), (185, 89), (328, 154)
        ]
        # Positive weights on the two upper bounds, negative on the lower.
        weights = {23: 621, 48: -724, 69: -159, 120: 262}
        assert sum(weights.values()) == sum(j * w for j, w in weights.items()) == 0
        assert sum(sample[j][0] * w for j, w in weights.items()) == 0
        assert sum((sample[j][1] + (w > 0)) * w for j, w in weights.items()) == -46
        assert sum(map(abs, weights.values())) == 1766
        a, b, c, period, slack = 29, 394, 4176, 883, -23
    else:
        assert y == 662980
        a, b, c, period, slack = 60, 472, 4925, 1078, 75
    residuals = [a * j + b * m + c - k * period for j, (m, k) in sample.items()]
    assert min(residuals) == slack and max(residuals) == period - slack


def waiting(sites, chart, books, sample, early):
    """Predict an F receipt interval from Y. Then check F's own book."""
    p, _, d, _, _, f, y = sites
    word = books[f]
    outgoing, incoming = chart[f]
    slots = sorted((k, j) for j, (_, k) in sample.items())
    assert (slots[0], slots[-1]) == ((29, 23), (156, 121))
    target = {}
    predicted = {}
    for k in range(93, 155):
        nxt, j = next(pair for pair in slots if pair[0] >= k)
        assert nxt - k in (0, 1)
        target[k] = j
        predicted[k] = int(y == 662980) + 2 * (nxt - k)

    replies = sample[target[99]][1], sample[target[115]][1]
    assert replies == ((100, 115) if early else (99, 116))

    issues = [i for i, op in enumerate(word) if op == outgoing.index(y)]
    counts = Counter()
    for sender in (p, d):
        credited = [i for i, op in enumerate(word) if op == 3 + incoming.index(sender)]
        for k, j in target.items():
            start, end = credited[k - 1], issues[j - 1]
            assert issues[j - 2] < start < end
            delta = sum(op >= 3 for op in word[start + 1:end])
            if sender == p:
                assert delta == predicted[k]
                counts[delta] += 1
            if k in (99, 115):
                long = predicted[k] >= 2
                first = incoming.index(sender) < incoming.index(d if sender == p else p)
                assert delta == int(first) + 2 * long
                assert end - start == 1 + int(first) + 4 * long
    return counts


def changed(lab, pair):
    """Compare the whole late control histories through settlement."""
    _, _, _, _, _, f, y = lab["sites"]
    early, late = (lab["runs"][pair + s] for s in ("early", "late"))
    assert early["marks"][1] == late["marks"][1]
    assert early["bills"] == late["bills"]
    a, b = early["words"], late["words"]
    assert {u for u in a.keys() | b.keys() if a.get(u) != b.get(u)} == {str(f)}
    expected = (207, 242) if y == 662980 else (206, 241)
    assert ECHO["changes"](early["marks"][0], late["marks"][0]) == [
        (75, 204, expected[0]), (90, expected[1], 239)
    ]


def relay(word, station, y_door, period, arrivals, centre):
    """Local gaps from the previous three codes and the newly observed code."""
    spacing = arrivals[2] - arrivals[1]

    def phase(history):
        x = history[-1]
        if x >= 3:
            return arrivals[x - 3]
        # A burst contains at most three consecutive issues in cyclic order.
        n = 1
        while n < len(history) and history[-n - 1] < 3:
            n += 1
        ahead = (y_door - history[-n]) % 3
        return centre + spacing * (n - 1 - ahead)

    dates = {}
    start = [i for i, x in enumerate(word) if x == 4]
    first, last = start[28], start[156]
    t = 29 * period + arrivals[1]
    dates[station, first + 1] = t
    for i in range(first + 1, last + 1):
        before, after = word[i - 3 : i], word[i - 2 : i + 1]
        wraps = word[i] in (3, 4) and word[i - 1] < 3
        gap = phase(after) - phase(before) + period * wraps
        assert gap >= spacing
        t += gap
        dates[station, i + 1] = t
    assert t == 157 * period + arrivals[1]
    return dates


def flights(sites, chart, books, sent, receipts, sample, *, reader=None, floor=False):
    """Exhibit dates on every contact. These dates are possible explanations."""
    p, h, d, _, _, f, y = sites
    if reader is None:
        reader = y
    incoming = {v: u for u, v in sent.items()}
    events = [(u, i) for u, w in books.items() for i in range(1, len(w) + 1)]
    turns = {}
    for u in (p, d):
        door = chart[u][0].index(f)
        launches = [i for i, op in enumerate(books[u], 1) if op == door]
        for k in range(29, 158):
            turns[u, launches[k - 1]] = k
    for m, k in scale(books[h]).items():
        turns[h, receipts[h][m - 1]] = k - 1
    for j, (_, k) in sample.items():
        turns[reader, receipts[reader][j - 1]] = k

    # A reply from F to P must fit between two consecutive P launches.
    door = chart[f][0].index(p)
    launches = sorted(i for (u, i) in turns if u == p)
    assert any(
        sent[p, i][1] < j and i < sent[f, j][1] < next_i
        for i, next_i in zip(launches, launches[1:])
        for j in range(sent[p, i][1] + 1, sent[p, next_i][1])
        if books[f][j - 1] == door
    )

    sign = 1 if chart[f][1].index(p) < chart[f][1].index(d) else -1
    # Period, flight, offsets at P, D, H and the leaf, phase of receipt 3, strict.
    cases = [
        (2, 0, (0, 0, 0, 1), 0, False),
        (2, 1, (0, 0, 1, 2), 1, False),
        (100, 25, (0, 3 * sign, 26, 75), 10, True),
    ]
    if floor:
        # The two further vertices for the minimum gap at F.
        e = min(0, sign)
        cases.extend((
            (16, 0, (0, 2 * sign, 1, 8 + 2 * e), 2 * e - 2, True),
            (8, 1, (0, sign, 1, 6 + e), e, False),
        ))
    for period, flight, offsets, third, strict in cases:
        phase = dict(zip((p, d, h, reader), offsets, strict=True))
        dates = {x: period * k + phase[x[0]] for x, k in turns.items()}
        arrivals = [third, *sorted((flight, flight + phase[d]))]
        centre = phase[reader] - flight
        dates.update(relay(books[f], f, chart[f][0].index(y), period, arrivals, centre))
        assert EQUAL["exact"](events, dates, sent, incoming, flight, strict)
    return len(sent)


def check(full=True):
    size = calibration()
    contacts = 0
    errors = Counter()
    waits = Counter()
    combined = {}
    scales = {}
    controls, doubles, late = archive("books"), archive("double"), archive("late")
    assert len(controls) == len(doubles) == len(late) == 2
    for lab in controls:
        h = lab["sites"][1]
        book = lab["runs"]["FS112"]["words"][str(h)]
        scales[h] = scale(bytes.fromhex(book))
        for mark, k in scales[h].items():
            assert combined.setdefault(mark, k) == k
    assert len(combined) == 186
    for lab, other, last in zip(controls, doubles, late, strict=True):
        assert lab["sites"] == other["sites"] == last["sites"]
        assert set(lab["runs"]) == {a + b + "112" for a in "FYVW" for b in "SX"}
        pair = "VS" if lab["w"] == 662980 else "FS"
        assert set(other["runs"]) == set(last["runs"]) == {pair + s for s in ("early", "late")}
        changed(last, pair)
        for source, echo in ((lab, None), (other, 66), (last, 98)):
            for key in source["runs"]:
                misses, records = score(source, key, scales[lab["sites"][1]], echo)
                errors[echo] += misses
                if echo == 98:
                    waits.update(waiting(*records[:3], records[-1], key.endswith("early")))
                if full:
                    contacts += flights(*records, floor=True)
    assert errors == {None: 254, 66: 64, 98: 64}
    assert waits == {0: 100, 1: 100, 2: 24, 3: 24}
    if full:
        assert contacts == 384531
    return size, errors.total(), waits.total(), contacts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
