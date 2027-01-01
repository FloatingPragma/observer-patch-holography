"""Compare terminal work with H's two simultaneous rhythms on passive P registration."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "two_returns" / "coprime"
A = run_path(str(BASE / "check.py"))
DIGEST = "3e1867b492efb85f6852602dd15c93187a0308f769b17c26f4e3bfe9a8cf8066"


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def check_bills(sites, offset, chart, books, groups, tests):
    p, h, s, t, x = sites
    # The 16th completed P intake. Count issues through the same 16 P
    # contacts at S,T. No transfer to X is pending at this cut.
    c = sum(map(len, groups[1:17]))
    stock = Counter({p: 321 - 48 + c, s: 1, t: 1, x: 1})
    hand = Counter()
    for u in (s, t):
        pos = n = 0
        for g in range(1, 17):
            first = pos
            while books[u][pos] >= 3:
                pos += 1
            incoming = [chart[u][1][k - 3] for k in books[u][first:pos]]
            assert incoming.count(p) == 1
            issues = books[u][pos : pos + len(incoming)]
            assert all(k < 3 for k in issues)
            if u == s:
                nx = sum(chart[s][0][k] == x for k in issues)
                if g == 16:
                    assert not nx
                n += nx
            pos += len(issues)
        hand[u] = (pos // 2 + (offset if u == t else 0)) % 3
        if u == s:
            assert all(
                k >= 3 and d < 3
                for k, d in zip(
                    books[x][: 2 * n : 2], books[x][1 : 2 * n : 2], strict=True
                )
            )
            hand[x] = n % 3
    menu = {
        "base": (t, 0),
        "first": (t, 1),
        "second": (t, 2),
        "S": (s, 24),
        "X": (x, 24),
        "T": (t, 24),
    }
    assert tests.keys() == menu.keys()
    for name, (station, dose) in menu.items():
        bank, door = stock.copy(), hand.copy()
        bank[station] += dose
        active = (t,) if station == t else (s, x)
        posts = defaultdict(bytearray)
        while any(bank[u] > 1 for u in active):
            for u in active:
                if bank[u] <= 1:
                    continue
                k = door[u]
                door[u] = (k + 1) % 3
                posts[u].append(k)
                v = chart[u][0][k]
                bank[u] -= 1
                bank[v] += 1
                if v >= 0:
                    posts[v].append(3 + chart[v][1].index(u))
        if dose == 24:
            assert door == hand
        assert {str(u): word.hex() for u, word in posts.items()} == tests[name]["posts"]
        A["PURCHASE"](chart, bank, door, (p,), tests[name]["bill"])


def contact(u, v, books, chart, marks):
    # P and H are each other's only route to the opposite side.
    sent = []
    count = 0
    for k in books[v]:
        if k >= 3:
            count += 1
        elif chart[v][0][k] == u:
            sent.append(count)
    dates = [0]
    number = [0]
    latest = 0
    for k in books[u]:
        if k < 3:
            continue
        if chart[u][1][k - 3] == v:
            latest = sent[len(dates) - 1]
            dates.append(len(number))
        assert marks[len(number) - 1] == latest
        number.append(len(dates) - 1)
    assert len(marks) == len(number) - 1 and len(dates) == len(sent) + 1
    return dates, number


def denominator(depth):
    previous, current = 0, 1
    for _ in range(depth):
        previous, current = current, 3 * current - previous
    return current


def forecast(requests, x_period):
    # Only the X pilot, the reference bill and the two short T assays.
    scale = Q(1, x_period) * 24 / (requests["base"] - requests["X"])
    period = denominator(1)
    saving = Q(24, period) / scale
    phase = 1 + sum(requests[k] == requests["base"] for k in ("first", "second"))
    return scale, saving, [17 + phase + i for i in range(0, 72, period)]


def compare(lab, key, new):
    row = lab["runs"][key]
    p, h, s, t, x = lab["sites"]
    chart, books = A["audit"](lab, row, int(key))
    groups = books[p].split(bytes(range(3)))
    away, home = new["marks"]
    contact(p, h, books, chart, away)
    dates, counts = contact(h, p, books, chart, home)
    # Calibration arm. X and H registered on the earlier matched release.
    outside, inside = row["marks"]["XH"]
    xdates = []
    for i, m in enumerate(inside, 1):
        if 18 <= counts[i] <= 89 and m > inside[i - 2]:
            assert dates[counts[i]] == i and counts[i] - counts[outside[m - 1]] == 3
            xdates.append(counts[i])
    assert len(xdates) == 9 and all(
        j - i == denominator(2) for i, j in zip(xdates, xdates[1:])
    )
    tests = new["tests"]
    request = {k: test["bill"]["requests"][0].count("1") for k, test in tests.items()}
    scale, saving, expected = forecast(
        {k: request[k] for k in ("base", "first", "second", "X")}, xdates[1] - xdates[0]
    )
    assert scale == 1 and saving == request["base"] - request["T"] == 8
    assert request["base"] - request["S"] == 9

    # One H notebook. Each successive reported P count includes one H
    # payment plus the two binary branch payments. Use the archived
    # proper-divisor decomposition on the first 24 of the 72 differences.
    c = {j: home[dates[j] - 1] for j in range(17, 90)}
    d = [c[j + 1] - c[j] - 1 for j in range(17, 89)]
    slow, fast = A["recover"]({24 + i: 2 * i - sum(d[:i]) for i in range(25)})
    assert d == [slow[i % 8] + fast[i % 3] for i in range(72)]
    seen = [18 + i for i in range(72) if fast[i % 3]]
    assert seen == expected
    assert Q(len(seen), 72) == scale * Q(request["base"] - request["T"], 24)

    # Withheld inlets and matched return marks. At T's reply j, its
    # reported P credit indexes the H reading last carried through P.
    out, back = row["marks"]["PT"]
    span = []
    for j in range(17, 89):
        senders = [chart[p][1][k - 3] for k in groups[j]]
        assert senders.count(h) == 1
        assert senders.count(s) == slow[(j - 17) % 8]
        assert senders.count(t) == fast[(j - 17) % 3]
        if t in senders:
            received = c[j] + senders.index(t) + 1
            assert c[j] < received <= c[j + 1]
            assert out[received - 1] == j and back[j - 1] == c[j]
            origin = away[back[j - 1] - 1]
            assert counts[dates[j + 1]] - counts[origin] == 2
            span.append(dates[j + 1] - origin)
    assert len(span) == 24 and set(span) == {2, 3, 4}
    check_bills(lab["sites"], int(key), chart, books, groups, tests)
    print(
        p,
        key,
        request,
        "first H report",
        seen[0],
        "T raw credit spans",
        sorted(set(span)),
    )
    return seen


def two_inputs():
    # Separate apparatus with two length-two branches and unequal drive.
    control = BASE.parent / "susceptibility"
    reader = run_path(str(control / "read.py"))
    for lab in archive(control / "records.json.gz", reader["DIGEST"]):
        sites = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        run = lab["runs"]["00"]
        reader["replay"](chart, sites, "00", run)
        for arm, inputs in ((3, 1), (5, 2)):
            _, leaf = reader["price"](run["tests"], arm)
            period = A["period"](list(reader["signal"](run, chart, sites, arm)))
            assert leaf == 1 and Q(1, period) == inputs * Q(leaf, 8)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    old = archive(BASE / "books.json.gz", A["DIGEST"])
    current = archive(HERE / "prices.json.gz", DIGEST)
    for lab, rows in zip(old, current, strict=True):
        a, b = (compare(lab, key, rows[key]) for key in ("0", "1"))
        assert set(a).isdisjoint(b)
    two_inputs()
