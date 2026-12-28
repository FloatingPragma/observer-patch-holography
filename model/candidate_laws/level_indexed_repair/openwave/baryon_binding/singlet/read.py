"""Cold-read working contacts and predict the eight tables and reserved comparison."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import permutations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CHECK = runpy.run_path(
    str(HERE.parents[1] / "charge_profile/shared_reference/read.py")
)["check_books"]
PERMS = set(permutations(range(3)))
OUTCOMES = tuple(product(range(3), repeat=3))
ALL = (0, 1, 2)


def local_count(books, site):
    return len(bytes.fromhex(books.get(str(site), "")))


def account(panel):
    raw = panel["doors"]
    doors = {int(k): v for k, v in raw.items()} if isinstance(raw, dict) else raw
    return doors, panel["priority"]


def check_prep(panel, books, z, f):
    doors, priority = account(panel)
    paid = CHECK(books, doors, priority)
    groups = panel["emitters"]
    assert panel["receivers"] == [5, 9, 13] and len(set(sum(groups, []))) == 9
    required = 0
    for o, group, a, b in zip(panel["receivers"], groups, z, f, strict=True):
        assert set(group) == set(doors[o])
        for site, slot in zip(group[:2], (a, b), strict=True):
            turns = (-slot) % 3
            required += turns
            assert sum(paid[site, d] for d in doors[site]) == turns
    assert sum(paid.values()) == required


def read_window(panel, window, settings, indices, previous):
    doors, priority = account(panel)
    paid = CHECK(window["books"], doors, priority)
    assert len(window["marks"]) == len(indices) and sum(paid.values()) == 12 * len(
        indices
    )
    output = []
    for i, marks in zip(indices, window["marks"], strict=True):
        observer = panel["receivers"][i]
        group = panel["emitters"][i]
        science, pilot = group[settings[i]], group[2]
        for site, count in ((science, 1), (pilot, 3)):
            assert all(paid[site, d] == count for d in doors[site])
        start = sum(local_count(book, observer) for book in previous)
        assert marks == [start, start + 4]
        raw = bytes.fromhex(window["books"][str(observer)])
        assert all(3 <= byte < 6 for byte in raw)
        arrivals = [priority[observer][byte - 3] for byte in raw]
        assert Counter(arrivals) == {science: 1, pilot: 3}
        output.append(arrivals.index(science))
    assert all(slot in range(3) for slot in output)
    return tuple(output)


def decode(panel):
    tables = {s: Counter() for s in product(range(2), repeat=3)}
    assert len(panel["cases"]) == 36
    repeats = collisions = 0
    assert set(panel["cases"]) == {
        "".join(map(str, z)) + "/" + "".join(map(str, f))
        for z, f in product(PERMS, repeat=2)
    }
    for key, case in panel["cases"].items():
        z, f = (tuple(map(int, name)) for name in key.split("/"))
        check_prep(panel, case["prep"], z, f)
        assert len(case["settings"]) == 8
        for name, window in case["settings"].items():
            settings = tuple(map(int, name))
            slots = read_window(panel, window, settings, ALL, [case["prep"]])
            assert slots == tuple((z, f)[s][i] for i, s in enumerate(settings))
            tables[settings][slots] += 1
        earlier = [case["prep"], case["settings"]["000"]["books"]]
        assert len(case["repeat"]) == 2
        for s, expected, window in zip((1, 0), (f, z), case["repeat"], strict=True):
            assert read_window(panel, window, (s,) * 3, ALL, earlier) == expected
            earlier.append(window["books"])
        repeats += 3
        altered = (z[0], z[1], z[1])
        check_prep(panel, case["controlPrep"], altered, f)
        assert (
            read_window(panel, case["control"], (0,) * 3, ALL, [case["controlPrep"]])
            == altered
        )
        collisions += 1
    patterns = {}
    for settings, counts in tables.items():
        assert sum(counts.values()) == 36
        if len(set(settings)) == 1:
            expected = {o: 6 if o in PERMS else 0 for o in OUTCOMES}
        else:
            pair = [i for i, s in enumerate(settings) if settings.count(s) == 2]
            expected = {o: 2 if o[pair[0]] != o[pair[1]] else 0 for o in OUTCOMES}
        assert all(counts[o] == expected[o] for o in OUTCOMES)
        patterns["".join(map(str, settings))] = [counts[o] for o in OUTCOMES]
    return dict(
        countsInLexicographicOrder=patterns,
        individualAnswersRestored=repeats,
        duplicateSourceDetected=collisions,
    )


def herald(panel):
    # Rational per-k sufficient statistics retain the actually observed counts.
    # Only the subsequent combination in witness.py uses the real-valued weights.
    pairs = {s: [[] for _ in range(3)] for s in ("00", "01", "10", "11")}
    assert set(panel["cases"]) == {
        "".join(map(str, z)) + "/" + str(k) for z, k in product(PERMS, range(3))
    }
    for key, case in panel["cases"].items():
        name, code = key.split("/")
        z, k = tuple(map(int, name)), int(code)
        f = tuple((k - i) % 3 for i in z)
        check_prep(panel, case["prep"], z, f)
        first = read_window(panel, case["first"], (0, 0, 0), (2,), [case["prep"]])[0]
        assert first == z[2] and set(case["choices"]) == pairs.keys()
        for name, window in case["choices"].items():
            a, b = map(int, name)
            x, y = read_window(
                panel, window, (a, b, 0), (0, 1), [case["prep"], case["first"]["books"]]
            )
            assert (x, y) == ((z, f)[a][0], (z, f)[b][1])
            if first == 2:
                pairs[name][k].append((1 - 2 * (x == a), 1 - 2 * (y == b)))
    result = {}
    for s, blocks in pairs.items():
        assert all(len(v) == 2 for v in blocks)
        means = [Fraction(sum(x * y for x, y in v), len(v)) for v in blocks]
        assert all(m.denominator == 1 for m in means)
        result[s] = [m.numerator for m in means]
    assert result == {
        "00": [-1, -1, -1],
        "01": [0, -1, 1],
        "10": [0, -1, 1],
        "11": [1, -1, -1],
    }
    return result


def load(name):
    with gzip.open(HERE / name, "rt") as f:
        return json.load(f)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    archive = load("books.json.gz")
    follow = load("herald.json.gz")
    assert set(archive) == set(follow) == {"ordinary", "reversed"}
    out = decode(archive["ordinary"])
    assert decode(archive["reversed"]) == out
    result = herald(follow["ordinary"])
    assert herald(follow["reversed"]) == result
    out.update(
        heraldedCorrelationByRelabelling=result,
        enrollmentsPerPriority=36,
        uniformCasesPerSetting=36,
        heraldEnrollmentsPerPriority=18,
        retainedPerChoicePerPriority=6,
    )
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as f:
            f.write(json.dumps(out, indent=2) + "\n")
    assert out == json.loads(path.read_text())
    print(
        "Checked all 216 joint probabilities, every repeat, collision control and heralded branch on both priorities."
    )


if __name__ == "__main__":
    main()
