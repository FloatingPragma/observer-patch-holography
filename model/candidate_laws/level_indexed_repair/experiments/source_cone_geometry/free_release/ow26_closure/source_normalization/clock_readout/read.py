"""Infer the work and the clocks from six closed rim counts."""

from collections import Counter, defaultdict, deque
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
SHELL = BASE["SHELL"]
load = BASE["load"]
groups = load(SHELL / "books.json.gz")["layers"]
inside = set(sum(groups[:-1], []))
rim = groups[-1]
ABC = sorted(groups[1])


def find(suffix):
    (u,) = [v for v in rim if str(v).endswith(suffix)]
    return u


W = find("788144")
METERS = (
    (find("788032"), 0),
    (124, 0),
    (find("788032"), 1),
    (102, 1),
    (find("788146"), 15),
    (48, 15),
)


def calibration():
    # Read only the two calibration transactions for each possible payer.
    blank = load(SHELL / "forecast.json.gz")
    result = {}
    for u, tape in blank["calibration"].items():
        address = int(u)
        a, b = [bytes.fromhex(tape[k][u]) for k in ("3", "4")]
        assert len(a) in (2, 3) and len(b) == 3 and a == b[: len(a)]
        assert {v % 8 for v in b} == {0, 1, 2}
        order = tuple(blank["rosters"][u]["doors"][v % 8] for v in b)
        assert len(set(order)) == 3
        for price in ("3", "4"):
            for out, v in zip(bytes.fromhex(tape[price][u]), order):
                (inc,) = bytes.fromhex(tape[price][str(v)])
                assert out // 8 == inc // 8 and 3 <= inc % 8 < 6
                assert blank["rosters"][str(v)]["incoming"][inc % 8 - 3] == address
        result[address] = (len(a) - 2, order)
    assert len(result) == 319 and all(result[u][0] == 0 for u in ABC)
    assert set(result[2][1]) == set(ABC)
    return result


def admission(chart, loaded, offset, u):
    # A single extra unit walks until an empty stop accepts it.
    path = []
    while loaded[u]:
        v = chart[u][1][offset[u] % 3]
        offset[u] += 1
        path.append((u, v))
        u = v
        assert len(path) < 100000
    loaded[u] = 1
    return path


def pulse(chart, filled, advance):
    # All three grants are paid at once. Compute the least issue counts
    # using the calibrated cyclic lists. No ordered pulse transcript is assumed.
    initial = {u: c for u, (c, _) in chart.items()}
    for u in ABC:
        initial[u] = int(u in filled)
    start = Counter({2: advance})
    issued = Counter()
    for _ in range(1000):
        tickets = Counter()
        for u, count in issued.items():
            for j in range(count):
                v = chart[u][1][(j + start[u]) % 3]
                tickets[u, v] += 1
        got = Counter()
        for (u, v), n in tickets.items():
            got[v] += n
        assert got.keys() <= chart.keys()
        available = {u: c + got[u] + 3 * (u == 2) for u, c in initial.items()}
        new = Counter({u: n - 1 for u, n in available.items() if n > 1})
        if new == issued:
            return (
                {u: n - issued[u] for u, n in available.items()},
                issued + start,
                tickets,
                got,
            )
        assert issued <= new
        issued = new
    raise AssertionError("Pulse has not closed")


def build():
    chart = calibration()
    menu = {}
    features = {}
    for advance in range(3):
        for bits in product((0, 1), repeat=3):
            filled = {u for u, b in zip(ABC, bits, strict=True) if b}
            if not set(chart[2][1][:advance]) <= filled:
                continue
            x, r, tickets, got = pulse(chart, filled, advance)
            cursors = r.copy()
            holdings = x.copy()
            survey = got.copy()
            key = []
            full = []
            for j in range(16):
                if j:
                    survey.update(
                        v for _, v in admission(chart, holdings, cursors, 124)
                    )
                full.extend(survey[u] for u in rim)
                key.extend(survey[u] for u, n in METERS if n == j)
            features[tuple(key)] = tuple(full)
            assert tuple(key) not in menu
            paths = [admission(chart, x, r, W) for _ in range(17)]
            menu[tuple(key)] = filled, advance, tickets, got, paths
    assert len(menu) == 14
    for i in range(6):
        assert len({s[:i] + s[i + 1 :] for s in menu}) < len(menu)
    limits(features)
    return menu


def limits(features):
    """Lower bound on meter count for any nonadaptive selection from this menu."""
    rows = list(features.values())
    assert [len({s[: k * 21] for s in rows}) for k in (1, 2, 15, 16)] == [
        10,
        13,
        13,
        14,
    ]
    pairs = list(combinations(rows, 2))
    partitions = {
        sum(1 << i for i, (a, b) in enumerate(pairs) if a[j] != b[j])
        for j in range(16 * 21)
    }
    witnesses = [[m for m in partitions if (m >> i) & 1] for i in range(len(pairs))]
    target = (1 << len(pairs)) - 1

    def possible(done, left):
        if done == target:
            return True
        if not left:
            return False
        # Every successful choice must distinguish this particular pair.
        available = min(
            (v for i, v in enumerate(witnesses) if not (done >> i) & 1), key=len
        )
        return any(possible(done | m, left - 1) for m in available)

    assert not possible(0, 5)


def measured(tape, u, roster):
    """Stop before the first acknowledged marker at this reader."""
    own = bytes.fromhex(tape["words"][str(u)])
    pos = next(i for i, x in enumerate(own) if x // 8 & 16)
    reply = own[pos]
    assert 3 <= reply % 8 < 6
    lamp = roster[str(u)]["incoming"][reply % 8 - 3]
    sent = bytes.fromhex(tape["lamps"][str(lamp)])
    assert len(sent) == 3 and {w % 8 for w in sent} == {0, 1, 2}
    (issue,) = [x for x in sent if roster[str(lamp)]["doors"][x % 8] == u]
    assert issue // 8 == reply // 8
    return own[:pos]


def amounts(survey, roster):
    return tuple(
        sum(x % 8 >= 3 for x in measured(survey[str(n)], u, roster)) for u, n in METERS
    )


def verify_path(predicted, shot, roster):
    out = {int(u): deque(bytes.fromhex(s)) for u, s in shot["books"].items()}
    mark = measured(shot["close"], W, roster)
    assert mark == bytes(out.get(W, ()))
    at = W
    for u, v in predicted:
        assert u == at
        a = out[u].popleft()
        b = out[v].popleft()
        assert a // 8 == b // 8 and a % 8 < 3 <= b % 8 < 6
        assert roster[str(u)]["doors"][a % 8] == v
        assert roster[str(v)]["incoming"][b % 8 - 3] == u
        at = v
    assert not any(out.values())
    return sum(w % 8 >= 3 for w in mark)


def price(jobs, roster):
    result = 0
    for u, releases in jobs:
        for i, receipt in enumerate(releases, 1):
            paid = BASE["ledger"](receipt, roster)
            assert bool(paid.get(u)) == (i == len(releases))
        result += len(releases)
    return result


def check():
    menu = build()
    panel = load(HERE.parent / "books.json.gz")
    data = load(HERE / "sealed.json.gz")
    assert data["visitor"] == W and data["cases"].keys() == panel["cases"].keys()
    assert len(panel["cases"]) == 15 and len(inside) == 47
    seen = Counter()
    passive = defaultdict(set)
    allshots = allpaid = 0
    words = {}
    for label, sample in data["cases"].items():
        # Determine every prediction before using the target ledgers.
        key = amounts(sample["readings"], data["roster"])
        seen[key] += 1
        filled, advance, tickets, got, paths = menu[key]
        original = panel["cases"][label]
        assert set(u for u, bid in original["source"] if len(bid) == 1) == filled
        assert len(bytes.fromhex(original["formation"].get("2", ""))) % 3 == advance
        assert price(original["adaptive"], panel["roster"]) == 6 - len(filled)
        pay = BASE["ledger"](original["pulse"], panel["roster"])
        assert Counter((u, v) for u, out in pay.items() for v in out) == tickets
        assert all(
            sum(x % 8 >= 3 for x in bytes.fromhex(original["pulse"].get(str(u), "")))
            == got[u]
            for u in inside
        )
        allpaid += sum(tickets.values())
        exterior = frozenset(
            (u, w) for u, w in original["pulse"].items() if int(u) not in ABC + [2]
        )
        passive[exterior].add(tuple(got[u] for u in [2] + ABC))
        readings = [
            verify_path(t, shot, data["roster"])
            for t, shot in zip(paths, sample["shots"], strict=True)
        ]
        allshots += sum(map(len, paths))
        words[label] = "".join(map(str, readings))
    assert allpaid == 515 and allshots == 2615
    assert (
        seen.keys() == menu.keys()
        and len(passive) == 10
        and sum(len(v) > 1 for v in passive.values()) == 2
    )
    assert words["012"] == words["paid"] == "00001100300200300"
    assert words["donor 1 plus 0,2"] == "00001100300200111"
    assert words["donor 2 plus 2"] == "00001111100200111"
    assert words["blank"] == "00000020030011111"
    print(
        len(seen),
        "profiles at six meters. All 15 prices, 705 interior counts,",
        allpaid,
        "pulse payments and",
        allshots,
        "later payments verified.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
