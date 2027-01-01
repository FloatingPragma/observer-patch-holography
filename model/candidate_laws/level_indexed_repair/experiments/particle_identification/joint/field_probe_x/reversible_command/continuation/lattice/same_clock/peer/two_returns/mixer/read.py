"""Forecast H from independent purchases at P and check native releases."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parent / "read.py"))
HARMONIC = run_path(str(HERE.parent / "pause/harmonic/read.py"))
ORDERS = ("FS", "FX", "YS", "YX")
BUDGETS = (0, 1, 3, 7, 10, 21)
TRIPLE = bytes(range(3))


def archive(name="books"):
    hashes = {
        "later": "ec755cee59e7266283aa521a57ca915408c5414dd58a0c6bc6171cadd6359954",
        "books": "b556ce3746da55f8f720d378a14a7bd44e6fcb18630226a4c83c8980416e9ebd",
        "second": "ec297420bcfff7d5693b3cd1cafee13fc44e54fbd0ca807313ec67a14779d645",
    }
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == hashes[name]
    return json.loads(raw)


def replay(lab, chart, key, panels, *, echo=None, double=False, echo_budget=56):
    p, h, d, s, x, f, y = sites = lab["sites"]
    w = lab["w"]
    late = echo is not None or key[2:] == "56"
    assert w == (y if late or key[2:] == "112" else chart[h][0][1])
    run = lab["runs"][key]
    stock = Counter(dict(zip(sites, (28, 321, 321, 1, 1, 1, 1), strict=True)))
    budget = echo_budget if echo is not None else int(key[2:])
    plan = {16: (s if key[1] == "S" else x, 1), 28: (p, budget)}
    if echo is not None:
        assert key[2:] in ("early", "late")
        plan[echo - int(key.endswith("early"))] = (f, 1)
        if double:
            assert echo in (66, 98)
            plan[echo + 3] = (f, 7)
            plan[echo + 16 - int(key.endswith("late"))] = (f, 1)
    buyers = (p, d) if echo is not None else ((d,) if late else (p,))
    first = {"F": (2, 0), "Y": (0, 2), "V": (1, 2), "W": (0, 1)}[key[0]]
    early = False
    hand, counts = Counter(), Counter()
    logs = defaultdict(bytearray)
    readers = (w, h)
    known = {r: Counter() for r in readers}
    marks = {r: [] for r in readers}
    inspect = key in {"FS21", "FX21", "VS21", "VX21"}
    carried = defaultdict(list)
    grants = defaultdict(list)
    bills = run["bills"]
    stops = set()
    t = idle = lane = 0
    while idle < 2:
        pending = defaultdict(list)
        paid = False
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                paid = True
                k = hand[u]
                logs[u].append(k)
                stock[u] -= 1
                hand[u] = (k + 1) % 3
                v = chart[u][0][k]
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for i in sorted(slots):
                u = chart[v][1][i]
                counts[v] += 1
                stock[v] += 1
                logs[v].append(3 + i)
                for r in readers:
                    kv = known[r]
                    if inspect and t <= 52:
                        carried[v].append(kv[u])
                    kv[v] = counts[v] if v == r else max(kv[v], kv[u])
                    if v in marks and v != r:
                        marks[v].append(kv[v])
                if (u, v) == (h, p):
                    t += 1
        if lane == 1:
            if t in (26, 27, 28):
                assert (
                    stock[s] == stock[f] == 1
                    and 1 <= stock[x] <= 2
                    and 1 <= stock[y] <= 2
                )
                assert hand[p] == 0 and logs[p].count(TRIPLE) == t
            if t == 8:
                assert not early
                stock[f] += first[0]
                stock[y] += first[1]
                for u, n in zip((f, y), first, strict=True):
                    if n:
                        grants[u].append((len(logs[u]), n))
                early = True
            if t == 28:
                assert stock[p] == 4
                assert {str(u): len(logs[u]) for u in sites} == run["cut"]
                APP["purchase"](chart, stock, hand, (p,), bills["initial"])
            if inspect and t in (28, 52):
                panels[t, key[:2]] = {
                    u: (bytes(word), tuple(grants[u]), tuple(carried[u]))
                    for u, word in logs.items()
                }
                assert all(len(carried[u]) == 2 * counts[u] for u in logs)
            if t in plan:
                v, n = plan.pop(t)
                stock[v] += n
                grants[v].append((len(logs[v]), n))
            if str(t) in bills:
                assert t not in stops
                stops.add(t)
                APP["purchase"](chart, stock, hand, buyers, bills[str(t)])
        lane = 1 - lane
        idle = 0 if paid else idle + 1
    expected = {"21": {*range(28, 37), 52}, "56": {*range(60, 69), 84}}
    target = (
        expected.get(key[2:], set()) if echo is None else {echo - 1, echo, echo + 1}
    )
    if double:
        target.update((echo + 15, echo + 16, echo + 17))
    assert early and stops == target and not plan
    assert run["marks"] == [marks[r] for r in readers]
    assert logs[d].count(TRIPLE) >= 92 and logs[h].count(TRIPLE) >= 92
    assert {str(u): log.hex() for u, log in logs.items()} == run["words"]
    assert stock[-1] == run["loss"] and all(stock[u] == 1 for u in stock if u >= 0)
    return sum(counts.values())


def rotate(chart, u, hand, count):
    return chart[u][0][hand : hand + count] + chart[u][0][: max(0, hand + count - 3)]


def step(chart, m, leaf, state, n):
    # Middle has no excess. Its leaf has at most one unit ready.
    a, b, r = state
    issue = n + int(m in rotate(chart, leaf, b, r))
    pay = rotate(chart, m, a, issue)
    return ((a + issue) % 3, (b + r) % 3, int(leaf in pay)), pay


def saturated(chart, p, m, leaf, n):
    states = set(product(range(3), range(3), range(2)))

    def image(S):
        return {step(chart, m, leaf, r, n)[0] for r in S}

    states = image(image(states))
    assert len(states) == 8 and states == image(states)
    answers = {}
    for start in states:
        state = start
        bits = []
        for _ in range(8):
            state, pay = step(chart, m, leaf, state, n)
            bits.append(int(p in pay))
        assert state == start
        answers[start] = tuple(bits)
    return answers


def invert(chart, sites):
    p, h, d, s, x, f, y = sites
    slow = saturated(chart, p, s, x, 1)
    fast = saturated(chart, p, f, y, 2)
    options = defaultdict(list)
    for i, j in product(slow, fast):
        b = tuple(2 - a - c for a, c in zip(slow[i], fast[j], strict=True))
        options[b].append((i, j))
    assert len(options) == 32 and all(len(v) == 2 for v in options.values())
    assert all(i == j and r != t for (i, r), (j, t) in options.values())
    assert all(fast[r] == fast[t] for (_, r), (_, t) in options.values())
    return options


def forecast(chart, sites, arms, budget):
    p, h, d, s, x, f, y = sites
    left, right = arms
    excess = 3 + budget
    hand = 0
    answers = []
    for _ in range(60):
        issues = min(excess, 3)
        dest = rotate(chart, p, hand, issues)
        hand = (hand + issues) % 3
        left, a = step(chart, s, x, left, int(s in dest))
        right, b = step(chart, f, y, right, 1 + int(f in dest))
        excess += 1 + int(p in a) + int(p in b) - issues
        answers.append(int(h in dest))
    return tuple(answers)


def contact(word, payer, n):
    groups = word.split(TRIPLE)
    assert len(groups) > n
    assert all(
        all(3 <= c <= 5 for c in g) and len(set(g)) == len(g) for g in groups[:n]
    )
    return tuple(int(payer in g) for g in groups[:n])


def price(bills, t):
    return bills[str(t)]["requests"][0].count("1")


def inputs(run, u):
    return bytes.fromhex(run["words"][str(u)])[: run["cut"][str(u)]]


def before(run, sites):
    p, h, d, s, x, f, y = sites
    H = inputs(run, h)
    return (
        inputs(run, p),
        inputs(run, d),
        (inputs(run, s), inputs(run, x)),
        (inputs(run, f), inputs(run, y)),
        (H, tuple(run["marks"][1][: sum(i >= 3 for i in H)])),
    )


def balanced(rows):
    for alternatives in zip(*rows, strict=True):
        a, b, c, d = alternatives
        assert Counter((a, d)) == Counter((b, c))
    assert len({a[-1] for a in rows}) == 1


def from_jobs(options, bills):
    amounts = [price(bills, i) for i in range(28, 37)]
    assert (amounts[0], amounts[8], price(bills, 52)) == (336, 343, 357)
    b = tuple(q - t for q, t in zip(amounts[1:], amounts))
    assert sorted(b) == [0, 0, 1, 1, 1, 1, 1, 2]
    assert HARMONIC["correlation"](b, b + b) == (9, 5, 5, 7, 6, 7, 5, 5, 9)
    k, x0 = HARMONIC["decode"](b)
    return k, x0, options[b]


def meter(chart, sites, options, run):
    p, h, d, s, x, f, y = sites
    k, x0, guesses = from_jobs(options, run["bills"])

    def auxiliary(r):
        out = []
        for _ in range(8):
            r, pay = step(chart, f, y, r, 2)
            out.append(int(d in pay))
        return tuple(out)

    a, c = [auxiliary(r) for _, r in guesses]
    bit = next(i for i in range(8) if a[i] != c[i])
    # D's uptake follows its own three issues.
    groups = bytes.fromhex(run["words"][str(d)]).split(TRIPLE)
    code = 3 + chart[d][1].index(f)
    answer = int(code in groups[29 + bit])
    pick = int(a[bit] != answer)
    assert tuple(int(code in g) for g in groups[29:37]) == (a, c)[pick]
    return k, x0, guesses[pick], guesses[1 - pick]


def check_first(lab, j, panels):
    p, h, d, s, x, f, y = sites = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    options = invert(chart, sites)
    runs = lab["runs"]
    balanced([before(runs[pair + "0"], sites)[1:] for pair in ORDERS])
    assert len({inputs(runs[pair + "0"], p) for pair in ORDERS}) == 4
    assert set(runs) == {pair + str(u) for pair in ORDERS for u in BUDGETS}
    total = miss = 0
    H = {}
    for pair in ORDERS:
        k, x0, arms, other = meter(chart, sites, options, runs[pair + "21"])
        assert k == (0 if pair in ("FS", "YX") else 2)
        assert x0 == (5 - j if pair[1] == "S" else 7 - j)
        for u in BUDGETS:
            key = pair + str(u)
            run = runs[key]
            total += replay(lab, chart, key, panels)
            assert before(run, sites) == before(runs[pair + "0"], sites)
            assert price(run["bills"], "initial") == 357
            bits = contact(
                bytes.fromhex(run["words"][str(h)]), 3 + chart[h][1].index(p), 88
            )
            assert bits[:28] == (1,) * 28
            assert forecast(chart, sites, arms, u) == bits[28:]
            miss += sum(
                a != b
                for a, b in zip(
                    forecast(chart, sites, other, u), bits[28:], strict=True
                )
            )
            H[pair, u] = bits
        for u in (0, 3):
            assert H[pair, u][28:80] == H[pair, u + 7][36:88]

    def read(u, n):
        return "".join(str(H[pair, u][n - 1]) for pair in ORDERS)

    assert read(3 * j, 44) == read(3 * j + 7, 52) == "1001"
    assert read(3 - 3 * j, 44) == ("1110", "1111")[j]
    assert read(1, 44) == ("1111", "1000")[j]
    if not j:
        assert read(0, 31) == read(21, 55) == "1001"
    return total, miss, H


def check_second(lab, j, prior, H, panels):
    p, h, d, s, x, f, y = sites = lab["sites"]
    assert sites == prior["sites"] and lab["w"] == prior["w"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    options = invert(chart, sites)
    tests = lab["runs"]
    assert set(tests) == {
        pair + str(u)
        for pair in ("VS", "VX", "WS", "WX", "FS", "FX")
        for u in (0, 7, 14, 21)
        if (
            pair[0] == "V"
            or (pair[0] == "W" and u != 14)
            or (pair[0] == "F" and u == 14)
        )
    }
    runs = prior["runs"] | tests
    total = miss = 0
    for key, run in tests.items():
        pair, u = key[:2], int(key[2:])
        ordinary = {"V": "F", "W": "Y", "F": "F"}[pair[0]] + pair[1]
        ref = runs[ordinary + "21"]
        other = runs[pair + "21"]
        assert other["bills"] == ref["bills"]
        assert inputs(run, p) == inputs(ref, p)
        assert (
            bytes.fromhex(other["words"][str(p)]).split(TRIPLE)[:53]
            == bytes.fromhex(ref["words"][str(p)]).split(TRIPLE)[:53]
        )
        total += replay(lab, chart, key, panels)
        assert price(run["bills"], "initial") == 357
        assert before(run, sites) == before(other, sites)
        k, x0, arms, rival = meter(chart, sites, options, other)
        if pair != ordinary:
            assert meter(chart, sites, options, ref) == (k, x0, rival, arms)
        bits = contact(
            bytes.fromhex(run["words"][str(h)]), 3 + chart[h][1].index(p), 88
        )
        assert bits[:28] == (1,) * 28
        assert bits[28:] == forecast(chart, sites, arms, u)
        miss += sum(
            a != b
            for a, b in zip(forecast(chart, sites, rival, u), bits[28:], strict=True)
        )
        H[pair, u] = bits

    pairs = ("FS", "VS", "FX", "VX")
    balanced([before(runs[pair + "0"], sites) for pair in pairs])
    for i in range(3):

        def read(t):
            return "".join(str(H[pair, i * 7][t - 1 + i * 8]) for pair in pairs)

        assert read((31, 53)[j]) == "1100"
        assert read((54, 35)[j]) == "1010"
        assert read((44, 40)[j]) == ("1000", "1110")[j]
        for pair in pairs:
            assert H[pair, 7 * i][28 + i * 8 :] == H[pair, 0][28 : 88 - i * 8]
    return total, miss


def check_panel(panels, p, d):
    """Compare isolated books including local grants and both incoming marks."""
    sizes = []
    for t in (28, 52):
        sets = [panels[t, k] for k in ("FS", "VS", "FX", "VX")]
        active = set.union(*(set(c) for c in sets))
        for u in active:
            a, b, c, e = (row.get(u) for row in sets)
            assert Counter((a, e)) == Counter((b, c)), (p, t, u)
        assert len({(row[p], row[d]) for row in sets}) == 4
        sizes.append(len(active))
    return tuple(sizes)


def check():
    out = []
    for j, (first, second) in enumerate(zip(archive(), archive("second"), strict=True)):
        panels = {}
        a, b, H = check_first(first, j, panels)
        c, e = check_second(second, j, first, H, panels)
        out.append(
            (a, b, c, e, check_panel(panels, first["sites"][0], first["sites"][2]))
        )
    return tuple(out)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
