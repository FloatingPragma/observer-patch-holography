"""Decode named bilateral local records, retain clock eligibility and count matched opportunities."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
RIG = PARENT["RIG"]
GRID = PARENT["GRID"]
OLD, SHIFT, RADIUS = 32590, 4**8, 44
HOME = OLD + SHIFT
STATIONS = RIG["STATIONS"]
IDS = {p: u + 2 * SHIFT for p, u in PARENT["IDS"].items()}
OLD_IDS = PARENT["IDS"]
REGION = PARENT["LAB"]["discs"]["region"]["region"]
PHASES = PARENT["PHASES"]
FIXED = PARENT["FIXED"]
look = PARENT["look"]
counts = PARENT["counts"]
PRIMARY = range(1477, 1485)
PATHS = [[(IDS[u], IDS[v]) for u, v in zip(path, path[1:])] for path in RIG["PATHS"]]


def decode(arm, expected):
    books = {int(u): bytes.fromhex(s) for u, s in arm["books"].items()}
    edges = []
    for paid in arm["payments"]:
        u, v = map(int, paid[:2])
        out, inc, debit, credit = paid[2:]
        assert out % 8 == PARENT["side"](u, v) and inc % 8 == PARENT["inlet"](v, u)
        assert [w for w in books[u] if w % 8 < 3][debit - 1] == out
        assert [w for w in books[v] if w % 8 >= 3][
            credit - 1
        ] == inc and inc // 8 == out // 8
        edges.append((u, v))
    if expected is None:
        assert (
            len(edges) == 2 and edges[0][0] == 2 * HOME and edges[0][1] == edges[1][0]
        )
    else:
        assert edges == expected
    series = []
    for p in STATIONS:
        u = IDS[p]
        for q in PARENT["CONTACTS"](p):
            v = IDS[q]
            out = PARENT["side"](v, u)
            inc = PARENT["inlet"](u, v)
            assert [w // 8 for w in books[v] if w % 8 == out] == [
                w // 8 for w in books[u] if w % 8 == inc
            ]
        word = bytes(w % 8 for w in books[u]).hex()
        reading = PARENT["READ"]["READ"]["decode"](
            u // 2, PARENT["OFFSETS"][p], False, word
        )
        series.append(PARENT["ticks"](reading))
    return series


def group(parts):
    return next(
        c for c in ("short", "unclosed", "multiple", "miss", "hit") if c in parts
    )


def classify(series, offsets):
    aggregate = counts()
    for offset in offsets:
        parts = [look(s, n + offset) for n, s in zip(PHASES, series, strict=True)]
        for i, ok in enumerate(parts):
            aggregate[i][ok] += 1
        aggregate[3][group(parts)] += 1
    return aggregate


def eligibility(book):
    ready = []
    for path in PATHS:
        flags = []
        for u, v in path:
            first = next(w % 8 for w in bytes.fromhex(book[str(u)]) if w % 8 < 3)
            flags.append(first == PARENT["side"](u, v))
        ready.append(flags)
    return ready


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def main():
    data = load(HERE / "books.json.gz")
    geometry = data["geometry"]
    old = REGION(OLD, RADIUS)
    new = REGION(HOME, RADIUS)
    assert set(old).isdisjoint(new) and {h + SHIFT: v for h, v in old.items()} == new
    for h in old:
        assert all(
            GRID["door"](202, 2 * (h + SHIFT), i)
            == (
                GRID["door"](202, 2 * h, i)[0] + 2 * SHIFT,
                GRID["door"](202, 2 * h, i)[1],
            )
            for i in range(3)
        )
    holes = [
        [h for h in sorted(dist) if GRID["drains"](202, 2 * h)] for dist in (old, new)
    ]
    assert holes == geometry["collectors"] and {h + SHIFT for h in holes[0]} != set(
        holes[1]
    )
    gaps = [
        min(d for h, d in REGION(IDS[p] // 2, 44).items() if GRID["drains"](202, 2 * h))
        for p in STATIONS
    ]
    assert min(gaps) > 13
    assert geometry["sensors"] == [IDS[p] for p in STATIONS]
    assert geometry["clocks"] == [IDS[PARENT["CONTACTS"](p)[2]] for p in STATIONS]
    assert geometry["homes"] == len(new)
    train = {}
    oldpos = load(HERE.parents[1] / "wider.json.gz")
    for delay in (0, 1):
        for label, arms in RIG["ARMS"].items():
            r = data["positive"][str(delay)][label]
            series = decode(r, [e for i in arms for e in PATHS[i]])
            original = PARENT["audit_tickets"](oldpos[f"202/44/0/{delay}"][label], True)
            prev = [PARENT["ticks"](original[p]) for p in STATIONS]
            train[f"{delay}/{label}"] = {
                "matched": [
                    a[: n + 1 + delay] == b[: n + 1 + delay]
                    for a, b, n in zip(series, prev, PHASES, strict=True)
                ],
                "outcomes": [
                    look(s, n + delay) for s, n in zip(series, PHASES, strict=True)
                ],
                "offset_zero": [
                    look(s, n) for s, n in zip(series, PHASES, strict=True)
                ],
            }
    programs = {
        "blank": [],
        "local": None,
        "both": PATHS[0] + PATHS[1],
        "swapped": PATHS[1] + PATHS[0],
        "left": PATHS[0],
        "right": PATHS[1],
        "twoLeft": PATHS[0][-1:],
        "twoRight": PATHS[1][-1:],
        "twoIn": [p[-1] for p in PATHS],
    }
    total = defaultdict(dict)
    details = {}
    paired = defaultdict(Counter)
    seen = defaultdict(set)
    for seed_string, row in data["ordinary"].items():
        seed = int(seed_string)
        cohort = "primary" if seed in PRIMARY else "conditioned"
        flags = eligibility(row["arms"]["blank"]["books"])
        assert flags == row["checks"]
        assert 0 < row["different"] < 2 * len(new)
        expected = {"local", "blank"}
        if all(p[-1] for p in flags):
            expected.update(("twoLeft", "twoRight", "twoIn"))
        if all(all(p) for p in flags):
            expected.update(("left", "right", "both", "swapped"))
        assert expected == set(row["arms"])
        exposures = {}
        details[seed_string] = {}
        for label in sorted(expected):
            arm = row["arms"][label]
            series = decode(arm, programs[label])
            hist = [(str(q), [q]) for q in FIXED] + [
                ("scan", range(2048)),
                ("even", range(0, 2048, 2)),
            ]
            for key, off in hist:
                parts = classify(series, off)
                where = total[f"{cohort}/{label}"].setdefault(key, counts())
                for acc, more in zip(where, parts, strict=True):
                    acc.update(more)
            trace = [
                group([look(s, n + q) for s, n in zip(series, PHASES, strict=True)])
                for q in range(2048)
            ]
            exposures[label] = trace
            seen[f"{cohort}/{label}"].add(
                tuple(arm["books"][str(IDS[p])] for p in STATIONS)
            )
            details[seed_string][label] = dict(
                clocks=list(map(len, series)),
                complete=sum(x in ("hit", "miss") for x in trace),
                hits=[q for q, r in enumerate(trace) if r == "hit"],
            )
            if label == "blank":
                assert all(s[:7] == [1] * 7 for s in series)
        for label, trace in exposures.items():
            for a, b in zip(trace, exposures["blank"], strict=True):
                if a in ("hit", "miss") and b in ("hit", "miss"):
                    paired[f"{cohort}/{label}"][f"{a}/{b}"] += 1
    for key, control in train.items():
        delay, label = key.split("/")
        hit = label in ("both", "swapped")
        assert all(control["matched"])
        assert control["outcomes"] == ["hit" if hit else "miss"] * 3
        assert control["offset_zero"] == ["hit" if hit and delay == "0" else "miss"] * 3

    def recorded(seed, arm):
        rows = data["ordinary"][str(seed)]["arms"][arm]["books"]
        return tuple(bytes.fromhex(rows[str(IDS[p])]) for p in STATIONS)

    assert all(
        recorded(1478, arm) == recorded(1478, "blank")
        for arm in data["ordinary"]["1478"]["arms"]
    )
    unchanged = recorded(1490, "blank")
    moving = recorded(1490, "both")
    assert all(
        recorded(1490, arm) == moving for arm in ("left", "swapped", "twoIn", "twoLeft")
    )
    assert all(recorded(1490, arm) == unchanged for arm in ("right", "twoRight"))
    assert recorded(1490, "local") not in (moving, unchanged)
    assert list(map(len, unchanged)) == list(map(len, moving)) == [5599, 5507, 5329]
    altered = [
        [i for i, (a, b) in enumerate(zip(u, v, strict=True), 1) if a != b]
        for u, v in zip(unchanged, moving, strict=True)
    ]
    assert [len(ids) for ids in altered] == [4, 7, 6]
    assert [ids[0] for ids in altered] == [4847, 5355, 4703]
    assert list(
        map(int, data["ordinary"]["1490"]["arms"]["twoLeft"]["payments"][0][:2])
    ) == [196229, 196252]
    print(
        "The single 196229→196252 reproduces all three detector books of the four-payment launch:",
        "lengths",
        list(map(len, moving)),
        "changed local entry ordinals",
        altered,
    )
    assert total["primary/blank"]["scan"][-1] == {"miss": 7044, "short": 9340}
    assert total["primary/blank"]["even"][-1] == {"miss": 3523, "short": 4669}
    assert total["conditioned/both"]["scan"][-1] == {"miss": 880, "short": 1168}
    screen = {int(k): v for k, v in data["screen"].items()}
    if screen:
        assert sorted(screen) == list(range(1485, max(screen) + 1))
        first = next(
            (s for s, v in sorted(screen.items()) if all(all(p) for p in v)), None
        )
        assert (
            first == max(screen)
            and data["ordinary"][str(first)]["checks"] == screen[first]
        )
    result = dict(
        geometry=geometry,
        collector_gaps=gaps,
        source_screen=len(screen),
        transfer=train,
        looks=total,
        paired_with_blank=paired,
        per_seed=details,
        distinct={k: len(v) for k, v in seen.items()},
    )
    raw = json.dumps(result, sort_keys=True, indent=2) + "\n"
    report = HERE / "counts.json"
    if sys.argv[1:] == ["--record"] and not report.exists():
        report.write_text(raw)
    assert report.read_text() == raw
    print("homes, collector counts, gaps:", len(new), list(map(len, holes)), gaps)
    print("positive control:", train)
    for key, arms in sorted(total.items()):
        print(
            key,
            "scan",
            dict(arms["scan"][-1]),
            "individual hits",
            [x["hit"] for x in arms["scan"][:3]],
            "fixed zero",
            dict(arms["0"][-1]),
        )
    print(
        "source screen",
        len(screen),
        max(screen, default=None),
        "distinct",
        result["distinct"],
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
