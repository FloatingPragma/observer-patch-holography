"""Independently predict the paid routes, then read the first two receipts at X."""

from collections import Counter, defaultdict
from copy import deepcopy
from dataclasses import replace
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
REPLAY = run_path(str(HERE.parent / "originals/read.py"))
OPT = REPLAY["OPT"]
PAIRS, SOURCES = OPT["PAIRS"], OPT["SOURCES"]
F, H, X, L, D = 32673433, 32673420, 32676889, 32676876, 32676894
R, SPARE, U = 32676866, 32676871, 32670725
FEEDER = (32673460, 32673467, 32673450, 32673517, 32673528,
          32673507, 32673510, 32673505, 32673416, 32673423, H, F)
ORBIT = (X, L, 32670739, 32670748, 32670725, 32676866, X, D,
         32676891, 32676874, 32676879, 32676872, 32670737)


def incoming(raw):
    words = bytes.fromhex(raw)
    assert len(words) >= 2 and words[0] % 8 == 5 and words[1] % 8 == 4
    return words[0] >> 3, words[1] >> 3


def candidates(left, right):
    """No setting labels. Allow arbitrary pairs on both paths."""
    common = left & right
    return {s for s in SOURCES if s & common == s and
            all(2 <= m.bit_count() <= 2 + s.bit_count() for m in (left, right))}


def predict(original, trees, arm, source, p, q, mode):
    """Derive the new compact books from the one-arm measurements and adjacency."""
    books = defaultdict(bytearray)
    old = original["rows"][f"{p}/0"]["books"]
    for key, raw in old.items():
        books[int(key)] = bytearray.fromhex(raw)

    def pay(u, v, marks):
        books[u].append(8 * marks + REPLAY["peers"](u).index(v))
        books[v].append(8 * marks + 3 + REPLAY["inbound"](v).index(u))

    sites = {}
    colours = [mark for mark in (1, 2, 4, 8) if mark & q]
    for tree, palette, mark in zip(trees, OPT["PALETTES"], colours, strict=True):
        branch = tree[palette.index(mark)]
        for u, v in zip(branch, branch[1:]):
            pay(u, v, mark)
        sites[branch[-1]] = mark
    assert list(sites) == [32677844, 32677036]
    if mode == "common":
        before = books.pop(F)
        for u, v in zip(FEEDER[2:], FEEDER[3:]):
            pay(u, v, 0)
        # 32673420 precedes 32673438 in local inlet order.
        books[F].extend(before)
        pay(F, H, source)
        ink = source
    elif mode == "separate":
        for u, v in zip(FEEDER, FEEDER[1:-1]):
            pay(u, v, 1)
        ink = 1
    else:
        assert mode == "dark"
        return [{str(u): words.hex() for u, words in books.items()}]

    for u, v in zip(arm, arm[1:]):
        ink |= sites.get(u, 0)
        pay(u, v, ink)
    union = source | p | ink
    for u, v in zip(ORBIT, ORBIT[1:]):
        pay(u, v, union)
    stages = [{str(u): words.hex() for u, words in books.items()}]
    books.clear()
    for u, v in [(D, 32676893), (32676893, 32676868), (32676868, 32674307)]:
        pay(u, v, union)
    stages.append({str(u): words.hex() for u, words in books.items()})
    # The last four jobs retain the original directions. Pilot and K are blank.
    template = original["rows"]["3/0"]["work"][2:]
    for stage in template:
        stages.append({
            u: bytes((w % 8) + (8 * union if w >= 8 else 0)
                     for w in bytes.fromhex(raw)).hex()
            for u, raw in stage.items()
        })
    return stages


def route(pilot):
    """Trace the pilot by its issues and freeze this route for all other shots."""
    arm = [H, 32673043]
    while arm[-1] != X:
        u = arm[-1]
        words = bytes.fromhex(pilot[str(u)])
        door = next(w % 8 for w in words if w % 8 < 3)
        v = REPLAY["peers"](u)[door]
        assert v not in arm
        arm.append(v)
    assert len(arm) == 68 and arm[-2] == L
    return arm


def verify_trial(trial, prefix, expected):
    assert trial["stages"] == expected
    assert set(trial["signed"]) == {str(X), str(REPLAY["JOB"])}
    sites = {int(u) for stage in expected for u in stage}
    homes = {u: replace(prefix[u], pages=prefix[u].pages.copy())
             for u in sites | {REPLAY["JOB"]}}
    for stage in trial["stages"]:
        REPLAY["advance"](homes, stage)
    REPLAY["crosscheck"](homes, trial["signed"])
    assert homes[REPLAY["JOB"]].credit == int(len(expected) > 1)
    raw = expected[0][str(X)]
    pages = tuple(sorted(homes[X].pages.items()))
    return raw, tuple((key, *address) for key, address in pages)


def calibrated_currents():
    """Restrict the independent contact calibration to X and its neighbours."""
    particle = next(p for p in HERE.parents if p.name == "particle_identification")
    standards = OPT["load"](particle / "charge/books.json.gz")
    weights, _ = run_path(str(particle / "charge/read.py"))["calibrate"](standards)
    for u in (X, L, D, R):
        assert standards["rosters"][0][str(u)] == [
            list(REPLAY["peers"](u)), REPLAY["inbound"](u)
        ]
    assert [weights.get(u, 0) for u in (X, L, D, R)] == [0, 0, 2, 1]

    def read(raw):
        # The transfer carries the recipient's weight, including on returns.
        return tuple(weights.get(X if w % 8 >= 3 else REPLAY["peers"](X)[w % 8], 0)
                     for w in bytes.fromhex(raw))
    return read


def matched_levels():
    # The long prefix and original selectors are checked in the parent
    # packages. Include every member of the new selector trees, even idle ones.
    sites = set()

    def include(shots):
        for shot in shots.values():
            sites.update(int(u) for stage in shot["stages"] for u in stage)

    for row in OPT["load"](HERE / "books.json.gz").values():
        for key in ("rows", "dark", "separate"):
            include(row[key])
        sites.update(u for tree in row["trees"] for branch in tree for u in branch)
    for shots in OPT["load"](HERE / "clock.json.gz").values():
        include(shots)
    grid = OPT["GRID"]
    roster = {u: grid["peers"](u) for u in sites}
    for level in range(12, 203):
        assert not grid["G"]["compare"](roster, level, grid["image"])
    return len(sites)


def check():
    full = OPT["load"](HERE / "books.json.gz")
    optical = OPT["load"](HERE.parent / "books.json.gz")
    archive = OPT["load"](HERE.parent / "pages.json.gz")
    assert set(full) == {f"{sense}/{s}" for sense in (-1, 1) for s in SOURCES}
    arm = route(full["1/1"]["rows"]["3/12"]["stages"][0])
    result = Counter()
    current = calibrated_currents()
    for sense in (-1, 1):
        outcomes, detached = {}, {}
        for s in SOURCES:
            key = f"{sense}/{s}"
            old, row = optical[key], full[key]
            marks = dict(archive[key]["ink"])
            marks["32673460"] = 1
            for tree, palette in zip(row["trees"], OPT["PALETTES"], strict=True):
                for branch, mark in zip(tree, palette, strict=True):
                    if mark:
                        marks[str(branch[0])] = mark
            assert marks == row["marks"]
            prefix = defaultdict(REPLAY["Home"])
            for site, mark in marks.items():
                prefix[int(site)].mask = mark
            REPLAY["advance"](prefix, archive[key]["head"])
            assert prefix[1940].mask == s
            assert set(row["rows"]) == {f"{p}/{q}" for p, q in product(PAIRS, repeat=2)}
            assert set(row["dark"]) == set(map(str, PAIRS))
            assert set(row["separate"]) == (set(map(str, PAIRS)) if s == 2 else set())

            def test(trial, p, q, mode):
                stages = predict(old, row["trees"], arm, s, p, q, mode)
                reading = verify_trial(trial, prefix, stages)
                back = bytes.fromhex(stages[0].get(str(H), ""))
                assert (any(w % 8 == 5 for w in back)) == (mode == "common")
                assert current(reading[0]) == ((0,) if mode == "dark" else (0, 0, 0, 0, 2))
                result[mode] += 1
                return reading

            for p in PAIRS:
                dark = test(row["dark"][str(p)], p, 15 ^ p, "dark")
                assert dark[0] == old["rows"][f"{p}/0"]["books"][str(X)]
                if s == 2:
                    trial = row["separate"][str(p)]
                    detached[p] = test(trial, p, 15 ^ p, "separate")
                for q in PAIRS:
                    trial = row["rows"][f"{p}/{q}"]
                    view = test(trial, p, q, "common")
                    a, b = incoming(view[0])
                    assert (a, b) == (s | p, s | q)
                    outcomes[s, p, q] = view
                    overlap = (p & q).bit_count()
                    result["errors", overlap] += int((a & b) != s)
                    if not overlap:
                        assert candidates(a, b) == {s}
                        result["complementary"] += 1

        # No pair labels supplied. Compare analytic compatibility to every
        # actual collision on the whole menu, including overlapping choices.
        words, pages = defaultdict(set), defaultdict(set)
        for (s, p, q), view in outcomes.items():
            words[incoming(view[0])].add(s)
            pages[view].add(s)
        assert Counter(map(len, words.values())) == {1: 56, 2: 42, 4: 5}
        assert Counter(map(len, pages.values())) == {1: 116, 2: 22}
        for (a, b), values in words.items():
            assert candidates(a, b) == values
            assert (len(values) == 1) == (a != b and (a & b).bit_count() % 2 == 1)
        for view in outcomes.values():
            result["unique words"] += len(words[incoming(view[0])]) == 1
            result["unique pages"] += len(pages[view]) == 1
        for p in PAIRS:
            q = 15 ^ p
            assert all(len({incoming(outcomes[s, p, q][0])[i] for s in SOURCES}) == 4
                       for i in (0, 1))
            same = outcomes[1, p, q] == detached[p]
            assert same == (p == 3)
            assert outcomes[1, p, q] != outcomes[2, p, q]
            a = full[f"{sense}/1"]["rows"][f"{p}/{q}"]
            b = full[f"{sense}/2"]["separate"][str(p)]
            assert a["stages"][1:] == b["stages"][1:]
            if same:
                assert a["signed"] == b["signed"]
                result["distinct origins"] += 1
    assert [result["errors", j] for j in range(3)] == [0, 192, 72]
    return result


def add_clock(stages, late, powered):
    expected = deepcopy(stages)
    books = expected[0]
    if late:
        # The blank starts two contacts further back. The fork issues between
        # its receipts. The main and secondary optical guide books are fixed.
        for u, v in [(32673470, 32673467), (32673467, 32673450)]:
            door = REPLAY["peers"](u).index(v)
            receipt = 3 + REPLAY["inbound"](v).index(u)
            books[str(u)] = books.get(str(u), "") + bytes([door]).hex()
            books[str(v)] = bytes([receipt]).hex() + books.get(str(v), "")
        first, onward, main, second = bytes.fromhex(books[str(F)])
        assert first == 4 and onward % 8 == 5 and main % 8 == 2 and second % 8 == 0
        books[str(F)] = bytes([onward, main, first, second]).hex()
    if powered:
        assert REPLAY["peers"](R) == (X, SPARE, U)
        books[str(R)] = "000102" * 8 + books[str(R)]
        for u in (SPARE, U):
            slot = REPLAY["inbound"](u).index(R) + 3
            books[str(u)] = bytes([slot] * 8).hex() + books.get(str(u), "")
        a, b, send, back, onward = bytes.fromhex(books[str(X)])
        words = [3] * 6 + [a, 3] + ([3, b, send] if late else [b, send, 3])
        books[str(X)] = bytes(words + [back, onward]).hex()
    return expected


def date(raw):
    dates, turns = [], 0
    for word in bytes.fromhex(raw):
        if word == 3:
            turns += 1
        elif word % 8 in (4, 5):
            dates.append((turns, word >> 3))
    assert turns == 8 and len(dates) == 2
    return dates


def clock_check():
    trials = OPT["load"](HERE / "clock.json.gz")
    original = OPT["load"](HERE / "books.json.gz")
    archive = OPT["load"](HERE.parent / "pages.json.gz")
    counts = Counter()
    current = calibrated_currents()
    assert set(trials) == {"-1", "1"}
    for sense, series in trials.items():
        assert set(series) == {"late", "late_off", "separate", *map(str, SOURCES)}
        views = {}
        for case, timed in series.items():
            late = case.startswith("late")
            source = 1 if late else 2 if case == "separate" else int(case)
            key = f"{sense}/{source}"
            row = original[key]
            base = row["separate"]["3"] if case == "separate" else row["rows"]["3/12"]
            powered = case != "late_off"
            expected = add_clock(base["stages"], late, powered)
            prefix = defaultdict(REPLAY["Home"])
            for site, mark in row["marks"].items():
                prefix[int(site)].mask = mark
            REPLAY["advance"](prefix, archive[key]["head"])
            views[case] = verify_trial(timed, prefix, expected)
            assert current(views[case][0]) == (0,) * (12 if powered else 4) + (2,)
            if powered:
                (first, a), (second, b) = date(views[case][0])
                assert (first, second) == (6, 8 if late else 7)
                assert a & b == (1 if case == "separate" else source)
                counts[first, second] += 1
        assert views["1"] == views["separate"] != views["late"]
        assert series["1"]["signed"] == series["separate"]["signed"]
        regular = original[f"{sense}/1"]["rows"]["3/12"]
        assert views["late_off"][0] == regular["stages"][0][str(X)]
        assert series["late_off"]["signed"] == regular["signed"]
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check(), clock_check(), matched_levels(), "sites across levels")
