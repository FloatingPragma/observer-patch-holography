"""Compare paid books with the source-local and freely translated predictions."""

from collections import Counter
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "layout.py"))
READ = run_path(str(HERE.parent / "read.py"))
ROUTES = run_path(str(HERE.parent / "routes.py"))
TABLE, CENTRE, PATHS, STATIONS, ARMS = (
    RIG[k] for k in ("TABLE", "CENTRE", "PATHS", "STATIONS", "ARMS")
)


def route(armed, stop, paths=PATHS):
    position = {k: Counter(paths[a][k + 2] for a in armed) for k in (-2, -1, 0)}
    for k in range(-2, stop):
        after = Counter()
        for u, number in position[k].items():
            for door in range(number):
                after[ROUTES["walk"](TABLE, 1, k, u, door)] += 1
        if k < 0:
            assert position[k + 1] == after
        position[k + 1] = after
    return position


def certify():
    deliver = ROUTES["deliver"]
    assert deliver(TABLE[0], 0) == tuple(n for _, n in TABLE[1])
    assert deliver(TABLE[1], 1) == tuple(3 - n for _, n in TABLE[0])
    paths = [route((k,), 40) for k in range(2)]
    joint = route((0, 1), 40)
    resident = (CENTRE, (-1, -1), (-1, -2), (-1, -1))
    for t in range(41):
        single = Counter({resident[t % 4]: 1})
        assert all(p[t] == single for p in paths)
        outside = joint[t] - single
        assert sum(outside.values()) == 1
        if 4 <= t <= 32:
            translated = Counter({(a + 3, b): n for (a, b), n in outside.items()})
            assert joint[t + 8] == single + translated
    # Once the outside eight-step word has moved right, it can never meet
    # the resident again. The same physical stripe and parity recur.
    assert min(x for t in range(4, 12) for (x, _) in (joint[t] - paths[0][t])) == 0
    assert max(x for x, _ in resident) == 0
    return joint


@cache
def predicted(arm, point, paths):
    position = route(ARMS[arm], 52, paths)
    encoded = []
    for t in range(52):
        def issues(x):
            h, n = TABLE[t % 2][x[1] % 4]
            if t % 4 >= 2:
                h, n = (h + n) % 3, 3 - n
            previous = position[t - 2][x]
            total = n + position[t][x] - previous
            assert 0 <= total <= 3
            return [(h + previous + k) % 3 for k in range(total)]

        # All three detector stations have odd parity.
        if t % 2 == 1:
            encoded.extend(issues(point))
        else:
            for side, step in enumerate(RIG["LAB"]["STEPS"]):
                payer = RIG["LAB"]["add"](point, step, -1)
                if side in issues(payer):
                    encoded.append(3 + side)
    return readings(encoded)


def readings(word):
    # A local outgoing issue must close an intake before it can be read.
    return [int("0" in g) + int("1" in g) - 1 for g in READ["groups"](word) if "2" in g]


def books(level, row, paths):
    ids, offsets, _ = RIG["layout"](level, paths)
    result = {}
    for p, u in ids.items():
        raw = bytes.fromhex(row["books"][str(u)])
        word = bytes(k % 8 for k in raw).hex()
        result[p] = tuple(READ["decode"](u // 2, offsets[p], False, word))
    return result


def forecast(variant, arm, station, delay):
    base = [0] * 12
    if variant == 0:
        peaks = [2] if len(ARMS[arm]) == 2 else []
    else:
        peaks = [1 + variant * side for side in ARMS[arm]]
    for tick in peaks:
        k = tick - 1 + 2 * station + delay
        base[k:k + 2] = [1, -1]
    return base


def closed_prefix(word, n):
    seen = 0
    incoming = set()
    for i, op in enumerate(word, 1):
        if op < 3:
            seen += int(5 in incoming)
            incoming.clear()
            if seen == n:
                return i
        else:
            incoming.add(op)
    raise AssertionError("a funded issue must close each sampled clock intake")


def check_archive(filename, variant):
    paths = {0: PATHS, 2: RIG["TRAIN"], 4: RIG["LONG_TRAIN"]}[variant]
    data = json.loads(gzip.decompress((HERE / filename).read_bytes()))
    matching_prefixes = {}
    for key, runs in data.items():
        level, radius, reverse, delay = map(int, key.split("/"))
        ids, _, contacts = RIG["layout"](level, paths)
        assert set(runs) == set(ARMS)
        assert len({r["total"] for r in runs.values()}) == 1
        words_by_arm = {}
        same_as_blank = []
        for arm, row in runs.items():
            words = books(level, row, paths)
            words_by_arm[arm] = words
            expected = [(ids[x], ids[y]) for side in ARMS[arm]
                        for x, y in zip(paths[side], paths[side][1:])]
            assert [tuple(map(int, t[:2])) for t in row["early"]] == expected
            # Verify each early payment in both retained notebooks, even when
            # a source home is used on both paths or has already paid a clock.
            used = Counter()
            for t, (x, y) in zip(row["early"], expected, strict=True):
                for u, op in ((x, t[2]), (y, t[3])):
                    raw = bytes.fromhex(row["books"][str(u)])
                    i = row["cut"][str(u)] + used[u]
                    assert raw[i] == op and op < 6
                    used[u] += 1
            source_cut = row["cut"][str(ids[CENTRE])]
            before = words[CENTRE][:source_cut]
            assert before.count(4) == delay
            if delay:
                assert before[-1] == 4
            for i, p in enumerate(STATIONS):
                for side, neighbour in enumerate(contacts(p)):
                    # Both sides identify every payment by the same ordinal
                    # on that directed physical contact, through settlement.
                    assert words[p].count(side + 3) == words[neighbour].count(side)
                # Only the first N local clock receipts closed by an issue
                # enter the score. A clock appears once in each scored group.
                clock_groups = [g for g in READ["groups"](words[p]) if "2" in g]
                n = (11 if variant else 9) if radius == 44 else 9 if (
                    radius == 25 and i < 2 or radius == 15 and i == 0
                ) else 0
                assert len(clock_groups) >= n
                assert all(g.count("2") == 1 for g in clock_groups[:n])
                if radius == 44:
                    raw = bytes.fromhex(row["books"][str(ids[p])])
                    prefix = raw[:closed_prefix(words[p], n)]
                    overlap = (arm, i, delay)
                    assert matching_prefixes.setdefault(overlap, prefix) == prefix
                    assert all(k < 6 for k in prefix)
                if variant == 4 and delay and i == 2:
                    groups = {"blank": ["02", "02"], "left": ["12", "02"],
                              "right": ["2", "02"], "both": ["012", "2"],
                              "swapped": ["012", "2"]}
                    assert clock_groups[9:11] == groups[arm]
                pred = forecast(variant, arm, i, delay)
                ideal = [0] * delay + predicted(arm, p, paths)
                assert ideal[:11] == pred[:11]
                actual = readings(words[p])[:n]
                if variant == 4 and delay and i == 2 and arm == "right":
                    assert (pred[9:11], actual[9:11]) == ([1, -1], [-1, 0])
                    assert actual[:9] == pred[:9]
                else:
                    assert actual == pred[:n], (key, arm, i)

        for i, p in enumerate(STATIONS):
            def catches(arm):
                return readings(words_by_arm[arm][p])[:9]
            same_as_blank.append(catches("both") == catches("blank"))
            assert catches("swapped") == catches("both")
        assert same_as_blank == [i >= {15: 1, 25: 2, 44: 3}[radius] for i in range(3)]
        # Reversing the two mounted preparations preserves all remote books.
        for p in STATIONS:
            assert words_by_arm["both"][p] == words_by_arm["swapped"][p]
        print(key, "coincidence" if not variant else f"{variant}-tick train",
              "stations distinguished", 3 - sum(same_as_blank))
    return len(data) * len(ARMS)


def main():
    certify()
    counts = [check_archive(name, gap) for name, gap in (
        ("books.json.gz", 0), ("wider.json.gz", 0),
        ("train.json.gz", 2), ("long_train.json.gz", 4))]
    assert counts == [50, 20, 20, 20]
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "radiated-clocked-pulse" and deck["rows"] == ["OW-03", "OW-30"]
    held = []
    for f, paths in (("train.json.gz", RIG["TRAIN"]), ("long_train.json.gz", RIG["LONG_TRAIN"])):
        record = json.loads(gzip.decompress((HERE / f).read_bytes()))["202/44/0/0"]["both"]
        wave = readings(books(202, record, paths)[STATIONS[2]])[:10]
        held.append(", ".join(str(i) for i, n in enumerate(wave, 1) if n == 1))
    assert [item["value"] for item in deck["frames"][2]["values"]] == held
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
    print(sum(counts), "settled exposures; the third 202 reader distinguishes all three protocols at radius 44.")


if __name__ == "__main__":
    assert __debug__
    main()
