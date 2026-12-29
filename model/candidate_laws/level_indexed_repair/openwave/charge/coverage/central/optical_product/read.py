"""Recover the smallest identifications forced by P's incoming books alone."""

from collections import Counter
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = (
    HERE.parents[4]
    / "experiments/particle_identification/photon/charged_target/converted_pair"
)
STAR = run_path(str(OPT / "joint_star_read.py"))
load, peers, inbound = (STAR[k] for k in ("load", "peers", "inbound"))
P, K, Z = (STAR[k] for k in ("P", "K", "Z"))
SITES = (
    *STAR["COLD"]["STAR"],
    *(u for u in STAR["STAR"] if u not in STAR["COLD"]["STAR"]),
)
NAMES = dict(zip("CTMZNDW", SITES, strict=True))
HIT, CLOSE = (3 + inbound(P).index(u) for u in (Z, K))


def word(raw):
    """Count Z receipts per closing K receipt at P."""
    assert (HIT, CLOSE) == (5, 3)
    slots = []
    pending = 0
    for ticket in bytes.fromhex(raw):
        if ticket == CLOSE:
            slots.append(pending)
            pending = 0
        else:
            assert ticket == HIT and not pending
            pending = 1
    assert not pending and len(slots) == 210
    assert slots[:105] == slots[105:] and sum(slots[:105]) == 7
    return bytes(slots[:105])


def circle(w):
    """Forget which closure started the run, keeping forward clock order."""
    return min(w[i:] + w[:i] for i in range(len(w)))


def train(grid):
    """Any deterministic T update has to identify the targets of equal sources."""
    distinct = sorted(set(grid.values()))
    edges = {(grid[a, b], grid[a + 1, b]) for a in range(3) for b in range(3)}
    labels = {x: x for x in distinct}
    while True:
        next_class = {}
        for x, y in sorted(edges):
            old = labels[y]
            new = next_class.setdefault(labels[x], old)
            if old != new:
                labels = {k: new if v == old else v for k, v in labels.items()}
                break
        else:
            break
    order = []
    current = labels[grid[0, 0]]
    while current not in order:
        order.append(current)
        current = next_class[current]
    assert current == order[0] and set(order) == set(labels.values())
    code = {k: order.index(v) for k, v in labels.items()}
    assert len(distinct) == 6 and len(edges) == 9 and len(order) == 3
    assert all(code[x] == (a + b) % 3 for (a, b), x in grid.items())
    return code


def learn(books, mode):
    return train(
        {
            (a, b): circle(word(books[f"train/{a}/{b}"][mode]))
            for a, b in product(range(4), range(3))
        }
    )


def clear(panel, dose):
    """Independent replay from the seven local prices, with exterior held."""
    holdings = {u: panel[u][0] for u in SITES}
    ready = {u: panel[u][1] for u in SITES}
    for u in dose:
        holdings[u] += 1
    hits = 0
    while any(n > 1 for n in holdings.values()):
        for u in SITES:
            while holdings[u] > 1:
                v = peers(u)[ready[u]]
                holdings[u] -= 1
                ready[u] = (ready[u] + 1) % 3
                if v in holdings:
                    holdings[v] += 1
                hits += v == P
    assert all(n == 1 for n in holdings.values())
    return tuple(ready.values()), hits


def transitions():
    """One grant after priming, keeping all three doors at each site."""
    assert set(peers(K)).isdisjoint(SITES) and set(inbound(P)) & set(SITES) == {Z}
    assert set(SITES) == set(NAMES.values()) and len(SITES) == 7
    sides = {u: peers(u) for u in SITES}
    table = {}
    for state in product(range(3), repeat=7):
        table[state] = {}
        for letter, u in NAMES.items():
            doors = list(state)
            while u in sides:
                i = SITES.index(u)
                u = sides[u][doors[i]]
                doors[i] = (doors[i] + 1) % 3
            table[state][letter] = tuple(doors), int(u == P)
    return table


def view(table, start, mode):
    bits = []
    s = start
    for _ in range(210):
        s, b = table[s][mode]
        bits.append(b)
    assert bits[:105] == bits[105:] and sum(bits[:105]) == 7
    return bytes(bits[:105])


def exhaustive(table, code, mode):
    words = {s: view(table, s, mode) for s in table}
    assert len(set(words.values())) == 630
    classes = {s: code[circle(w)] for s, w in words.items()}
    assert Counter(classes.values()) == {0: 729, 1: 729, 2: 729}
    assert all(words[table[s][mode][0]] == w[1:] + w[:1] for s, w in words.items())
    steps = {}
    for k in NAMES:
        changes = {(classes[table[s][k][0]] - classes[s]) % 3 for s in table}
        assert len(changes) == 1
        steps[k] = changes.pop()
    other = "D" if mode == "W" else "W"
    assert steps == {"T": 1, "M": 1, "Z": 1, "N": 0, "C": 0, mode: 0, other: 2}
    # Check the seven full turns with all exterior receipts ignored.
    by_site = {NAMES[k]: v for k, v in steps.items()}
    assert all(
        (3 * w - sum(by_site.get(v, 0) for v in peers(u))) % 3 == 0
        for u, w in by_site.items()
    )
    return words, classes


def verify():
    books = load(HERE / "books.json.gz")
    assert all(set(row) == set("WD") for row in books.values())
    codes = {m: learn(books, m) for m in "WD"}
    # Reconstruct the numbered circular patterns in the observer table.
    ranks = {w: i for i, w in enumerate(sorted(codes["W"]), 1)}
    assert [
        [ranks[circle(word(books[f"train/{a}/{b}"]["W"]))] for a in range(4)]
        for b in range(3)
    ] == [[6, 1, 2, 6], [5, 2, 3, 5], [4, 6, 5, 4]]
    labels = {
        key: tuple(codes[m][circle(word(row[m]))] for m in "WD")
        for key, row in books.items()
    }
    assert (
        len(set(labels[f"panel/{a}/{b}"] for a, b in product(range(3), repeat=2))) == 9
    )
    paired = load(OPT / "paired_star.json.gz")
    STAR["verify"](paired)
    table = transitions()
    views = {m: exhaustive(table, codes[m], m) for m in "WD"}
    assert Counter(
        zip(views["W"][1].values(), views["D"][1].values(), strict=True)
    ) == {(a, b): 243 for a, b in product(range(3), repeat=2)}
    checked = set()

    def check(key, panel, expected, dose=""):
        assert key not in checked
        checked.add(key)
        assert labels[key] == tuple(n % 3 for n in expected)
        setting, _ = clear(
            STAR["price_panel"](panel), SITES + tuple(NAMES[k] for k in dose)
        )
        for m in "WD":
            assert views[m][0][setting] == word(books[key][m])

    dark = paired["trials"]["1/blank"]["prices"]["base"]
    for a, b in product(range(4), range(3)):
        check(f"train/{a}/{b}", dark, (a + b, a + b), "T" * a + "M" * b)
    for a, b in product(range(3), repeat=2):
        check(f"panel/{a}/{b}", dark, (-a, -b), "D" * a + "W" * b)
    for dose in ("DDD", "WWW", "C", "N", "Z", "TD"):
        check("test/" + dose, dark, {"Z": (1, 1), "TD": (0, 1)}.get(dose, (0, 0)), dose)
    for key, row in paired["trials"].items():
        case = key.split("/")[1]
        base = labels[key + "/base"]
        for cut, panel in row["prices"].items():
            t = int(
                case in ("last", "flight", "capture")
                and cut in ("at_T", "back_B", "at_D", "final")
            )
            d = int(case not in ("blank", "miss") and cut in ("at_D", "final"))
            check(key + "/" + cut, panel, (base[0] + t - d, base[1] + t))
        if case in ("flight", "last", "capture", "bypass"):
            prev = "entry" if case == "bypass" else "back_B"
            before = STAR["price_panel"](row["prices"][prev])
            after = STAR["price_panel"](row["prices"]["at_D"])
            assert {u for u in SITES if after[u] != before[u]} == {NAMES["D"]}
            u = NAMES["D"]
            assert after[u] == (before[u][0] + 1, before[u][1])
            x, y = (word(books[key + "/" + k]["D"]) for k in (prev, "at_D"))
            assert y == x[1:] + x[:1] and x != y
        duplicate = {
            "flight": "test/TD",
            "last": "test/TD",
            "bypass": "panel/1/0",
            "blank": "train/0/0",
            "miss": "train/0/0",
        }.get(case)
        if duplicate:
            assert books[key + "/final"] == books[duplicate]
            if "at_D" in row["prices"]:
                assert books[key + "/at_D"] == books[duplicate]
    assert checked == set(books)
    return books, labels, codes


def deck(books, labels, codes):
    def slots(cut, mode):
        w = word(books["1/flight/" + cut][mode])
        return ", ".join(str(i + 1) for i, b in enumerate(w) if b)

    def step(cut, mode):
        index = "WD".index(mode)
        return str(labels["1/flight/" + cut][index])

    def frame(title, work, observer, clock, reading, values):
        return dict(
            label=title,
            evidence="README.md",
            substrate=work,
            observer=observer,
            clock=clock,
            reading=reading,
            values=[dict(label=k, value=str(v)) for k, v in values],
        )

    return {
        "id": "optical-product",
        "title": "Can P detect D separately from its partner?",
        "rows": ["OW-01", "OW-12"],
        "preparation": "On a Level 202 optical release, T receives the first deposit and D the next. On matched copies, P counts hits while one worker receives repeated grants.",
        "scope": "P can isolate the change at D. Including B selects one of the two readings when its outside payment has zero weight. An independent electric turn remains open.",
        "frames": [
            frame(
                "Learn the rhythm at P",
                "Give T and M different numbers of grants. Use W to probe the seven workers together.",
                "P records a hit from Z or a gap before each closing payment.",
                "P hears seven hits in 105 closures. The pattern repeats.",
                "Ignore the starting slot. Six patterns remain. Some identical patterns lead to different patterns after one more T grant. Grouping those outcomes leaves three readings with a predictable next step.",
                [
                    ("T and M preparations", 12),
                    ("Patterns", len(codes["W"])),
                    ("Readings", len(set(codes["W"].values()))),
                    ("Ready-door settings checked", 3**7),
                ],
            ),
            frame(
                "Catch D before it pays",
                "Release once at 1940. T receives and returns work. B then pays D. Compare the cuts just before and after that payment.",
                "With the probe funded at W, P reads one step up at T and one down at D.",
                "P counts forward from the first closing receipt in each copy.",
                f"Before D receives, hits fall at {slots('back_B', 'W')}. After D receives, they fall at {slots('at_D', 'W')}. The last three move earlier. The change persists when D pays N.",
                [
                    (title, step(k, "W"))
                    for title, k in [
                        ("Opening", "base"),
                        ("After T returns work", "back_B"),
                        ("After B pays D", "at_D"),
                        ("After D pays", "final"),
                    ]
                ],
            ),
            frame(
                "Fund the probe at D",
                "Keep the same flight. Change only the worker receiving the repeated probe grants. Learn the patterns by the same rule.",
                "P still sees the extra receipt at D if the starting slot is marked.",
                "Every hit moves one slot earlier. The circular pattern stays the same.",
                "The pair now leaves a reading of one. Varying D and W independently gives all nine pairs of readings. Directly funding T and D reproduces both full books without a flight.",
                [
                    ("Before D receives", step("back_B", "D")),
                    ("After D receives", step("at_D", "D")),
                    (
                        "Pairs of readings",
                        len(
                            {
                                labels[f"panel/{a}/{b}"]
                                for a, b in product(range(3), repeat=2)
                            }
                        ),
                    ),
                ],
            ),
            frame(
                "Include the worker that paid both",
                "Hold the seven workers. Give B three grants so it pays T, D and one outside receiver, then returns to its opening price and door.",
                "P repeats both probes on nine different preparations.",
                "Each of B’s three recipients records its first credit.",
                "A count modulo three that includes B and ignores its outside payment must return to its start. Only the W probe does so. At a different payer, X, a third receiver outside the seven carries the missing step.",
                [
                    ("Preparations", 9),
                    ("W readings restored", 9),
                    ("D readings restored", 0),
                ],
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    books, labels, codes = verify()
    run_path(str(HERE / "extension.py"))["check"](globals(), books, labels, codes)
    assert json.loads((HERE / "replay.json").read_text()) == deck(books, labels, codes)
    print(
        f"Verified {len(books)} probe pairs, 2,187 settings, all nine reading pairs and four frames."
    )
