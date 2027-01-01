"""Audit two independent registrations, local prices and causal enclosure."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
APP = run_path(str(HERE.parent / "read.py"))
VERIFY = run_path(str(HERE.parent / "susceptibility/read.py"))
DIGEST = {
    "pilot": "bd455f336dcb9640f09d53cfc005ae8088e3699eddf4c27f2d093517b4d6db26",
    "joint": "6e5cf495168c51979e998156b9fa4629ea288b5cb6fe5dbfb3f40766aa14b5a8",
    "books": "28150be15d6f17a3ae505b0100d29fc5ac1070093d904b89fc113b7eb3933eb3",
}


def archive(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[name]
    data = json.loads(raw)
    assert [v["sites"][0] for v in data] == [662994, 1728332]
    return data


def replay(sites, chart, arm, run, marks, joint):
    """Independent lane replay of complete books including both passive registrations."""
    p, h, d, s, x, f, y = sites
    grants = {}
    if arm != "free":
        for u, letter in ((s, "S"), (f, "F")):
            if letter + "A" in arm:
                grants.update({16: (u, 8), 96: (u, 8)})
            if letter + "B" in arm:
                grants[48] = (u, 16)
    tested = set()
    if arm == "pilot":
        grants = {16: (f, 1), 32: (s, 1), 48: (s, 7), 64: (f, 7)}
    stock = Counter({v: 321 if v in (p, h, d) else 1 for v in sites})
    hand = Counter()
    logs = defaultdict(bytearray)
    registered = (h, x, y)
    known = {u: Counter() for u in registered}
    counts = Counter()
    front = defaultdict(list)
    idle = lane = t = 0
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
                hand[u] = (k + 1) % 3
                stock[u] -= 1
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
                for source in registered:
                    kv = known[source]
                    kv[v] = counts[v] if v == source else max(kv[v], kv[u])
                    if v in registered and v != source:
                        front[v, source].append(kv[v])
                if v == p and u == h:
                    t += 1
        if lane == 1 and t <= 108:
            if t in grants:
                target, dose = grants[t]
                stock[target] += dose
            if arm == "pilot" and t == 80:
                stock[f] += 8
                stock[s] += 8
            if str(t) in run["bills"]:
                assert t not in tested
                tested.add(t)
                APP["purchase"](
                    chart, stock, hand, (p, d) if joint else (p,), run["bills"][str(t)]
                )
            if t == 104 and joint:
                VERIFY["sample"](
                    chart, sites, stock, hand, 5, 0, 0, run["bills"]["clear"], True
                )
        idle = 0 if paid else idle + 1
        lane = 1 - lane
    assert {str(u): w.hex() for u, w in logs.items()} == run["words"]
    assert stock[-1] == run["loss"] and max(v for k, v in stock.items() if k >= 0) == 1
    for tag, u in zip("XY", (x, y), strict=True):
        assert marks[tag + arm] == [front[u, h], front[h, u]]
    assert tested == ({32, 72, 104, 108} if joint else {32, 72, 104})
    return sum(counts.values())


def prices(bill):
    return tuple(s.count("1") for s in bill["requests"])


def savings(runs, key, t):
    def count(arm):
        record = runs[arm]["bills"][str(t)]
        return prices(record["bill"] if t == "clear" else record)

    return tuple(a - b for a, b in zip(count("free"), count(key), strict=True))


def buyer_prediction(runs, key):
    """Use no grant schedule, source word or timing datum from the new runs."""
    changes = {}
    for t in (32, 72):
        p, d = savings(runs, key, t)
        assert p % 3 == d % 3 == 0
        # Price per complete turn from the separate eight-unit purchases.
        changes[t] = {"X": (p - d) // 3, "Y": d // 3}
    return changes


def read_marks(lab, arm, name):
    """Map the two exact H receipt numbers in each report to H's P counts."""
    p, h = lab["sites"][:2]
    marks, reports = lab["marks"][name + arm]
    word = bytes.fromhex(lab["runs"][arm]["words"][str(h)])
    payer = 3 + lab["chart"][str(h)][1].index(p)
    count = [0]
    times = {}
    for i, (code, m) in enumerate(
        zip((v for v in word if v >= 3), reports, strict=True), 1
    ):
        count.append(count[-1] + int(code == payer))
        if m and m not in times:
            assert marks[m - 1] < i
            times[m] = (count[marks[m - 1]], count[i], marks[m - 1], i)
    return times


def enclose(a, b):
    # The exact ordinal of H's first returning receipt in A and last
    # outward mark in A defines the same two H events in B.
    left, right = a[0][3], a[1][2]
    assert left < right
    assert left <= b[0][2] and b[1][3] <= right
    lo, hi = [j[1][0] - j[0][1] for j in (a, b)]
    assert lo > b[1][1] - b[0][0]
    return lo, hi


def paired(lab, arms, book, site):
    left, right = arms
    # Entire payment histories agree for these three observers.
    for u in lab["sites"][1], lab["sites"][4], lab["sites"][6]:
        a, b = (lab["runs"][k]["words"][str(u)] for k in arms)
        assert a == b
    for branch, tag in (("S", "X"), ("F", "Y")):
        if branch not in left:
            assert book[left, tag] == book[right, tag]
            continue
        a, b = (book[k, tag] for k in arms)
        if branch + "B" in left:
            a, b = b, a
        assert enclose(a, b) == (45, 29 if tag == "X" else 37)
    if left == "SAFB":
        # A retrospective comparison using one earlier Y return.
        y1 = 33 + site
        ys = {k: tuple(read_marks(lab, k, "Y")[i] for i in (y1, y1 + 33)) for k in arms}
        for k in arms:
            x, y = book[k, "X"], ys[k]
            outer, inner = (x, y) if k == left else (y, x)
            assert outer[0][3] <= inner[0][2] and inner[1][3] <= outer[1][2]
            assert tuple(i[1][0] - i[0][0] for i in (x, y)) == (
                (48, 36) if k == left else (32, 44)
            )


def check():
    original = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    total = 0
    shifts = {}
    for site, (single, joint, old) in enumerate(
        zip(archive("books"), archive("joint"), original, strict=True)
    ):
        assert single["sites"] == joint["sites"] == old["sites"]
        assert set(single["runs"]) == {"free", "SA", "SB", "FA", "FB"}
        assert set(joint["runs"]) == {"free", "FA", "SAFB", "SBFA"}
        p, h, d, s, x, f, y = single["sites"]
        for arm in ("free", "FA"):
            for field in ("words", "loss"):
                assert single["runs"][arm][field] == joint["runs"][arm][field]
            for tag in "XY":
                assert single["marks"][tag + arm] == joint["marks"][tag + arm]
        assert single["runs"]["free"]["words"] == old["runs"]["free"]["words"]
        for tag in "XY":
            assert single["marks"][tag + "free"] == old["marks"][tag + "free"]
        # Establish the two reference phases on the old control only.
        periods = {"X": 8, "Y": 4}
        ticks = {"X": (17, 35), "Y": (33 + site, 69 + site)}
        base = {"X": (44 - site, 92 - site), "Y": (43 + site, 91 + site)}
        for lab in (single, joint):
            dual = lab is joint
            book = {}
            chart = {int(k): v for k, v in lab["chart"].items()}
            runs = lab["runs"]
            for arm, run in runs.items():
                total += replay(lab["sites"], chart, arm, run, lab["marks"], dual)
                if dual:
                    changes = buyer_prediction(runs, arm)
                for branch, tag in (("S", "X"), ("F", "Y")):
                    observed = read_marks(lab, arm, tag)
                    endpoints = tuple(observed[n] for n in ticks[tag])
                    if dual:
                        cycles = tuple(changes[t][tag] for t in (32, 72))
                    else:
                        cycles = {
                            "free": (0, 0),
                            branch + "A": (1, 1),
                            branch + "B": (0, 2),
                        }.get(arm, (0, 0))
                    expected = tuple(
                        t - n * periods[tag]
                        for t, n in zip(base[tag], cycles, strict=True)
                    )
                    assert tuple(r[0] for r in endpoints) == expected
                    assert all(r[1] - r[0] == 3 for r in endpoints)
                    if dual:
                        # A second return in each window checks the predicted frequency.
                        for n, forecast in zip(ticks[tag], expected, strict=True):
                            previous = forecast - periods[tag]
                            assert observed[n - 3][:2] == (previous, previous + 3)
                    book[arm, tag] = endpoints
                    shifts[p, arm, tag] = expected[1] - expected[0]
            if dual:
                paired(lab, ("SAFB", "SBFA"), book, site)
                for arm, early, late, last in (
                    ("SAFB", (3, 0), (9, 6), (12, 6)),
                    ("SBFA", (3, 3), (9, 3), (11, 5)),
                    ("FA", (3, 3), (3, 3), (5, 5)),
                ):
                    assert [savings(runs, arm, t) for t in (32, 72, 104)] == [
                        early,
                        late,
                        last,
                    ]
                    final = 6 if arm == "FA" else 12
                    assert savings(runs, arm, 108) == (final, 6)
                    assert savings(runs, arm, "clear") == (final,)
            else:
                for branch in "SF":
                    paired(lab, (branch + "A", branch + "B"), book, site)
                    for mode in "AB":
                        arm = branch + mode
                        expected = (
                            (3, 3, 5 if branch == "F" else 6)
                            if mode == "A"
                            else (0, 6, 6)
                        )
                        assert (
                            tuple(savings(runs, arm, t)[0] for t in (32, 72, 104))
                            == expected
                        )
    return total, shifts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
