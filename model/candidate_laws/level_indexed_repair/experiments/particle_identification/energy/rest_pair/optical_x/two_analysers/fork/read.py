"""Independently predict the paid routes, then read the first two receipts at X."""

from collections import Counter, defaultdict
from copy import deepcopy
from itertools import product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
REPLAY = run_path(str(HERE.parent / "originals/read.py"))
OPT = REPLAY["OPT"]
PAIRS, SOURCES = OPT["PAIRS"], OPT["SOURCES"]
F, H, X, L, D = 32673433, 32673420, 32676889, 32676876, 32676894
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
    sites = {int(u) for stage in expected for u in stage}
    homes = {u: deepcopy(prefix[u]) for u in sites | {REPLAY["JOB"]}}
    for stage in trial["stages"]:
        REPLAY["advance"](homes, stage)
    REPLAY["crosscheck"](homes, trial["signed"])
    assert homes[REPLAY["JOB"]].credit == int(len(expected) > 1)
    raw = expected[0][str(X)]
    pages = tuple(sorted(homes[X].pages.items()))
    return raw, tuple((key, *address) for key, address in pages)


def check():
    full = OPT["load"](HERE / "books.json.gz")
    optical = OPT["load"](HERE.parent / "books.json.gz")
    archive = OPT["load"](HERE.parent / "pages.json.gz")
    assert set(full) == {f"{sense}/{s}" for sense in (-1, 1) for s in SOURCES}
    arm = route(full["1/1"]["rows"]["3/12"]["stages"][0])
    result = Counter()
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


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check())
