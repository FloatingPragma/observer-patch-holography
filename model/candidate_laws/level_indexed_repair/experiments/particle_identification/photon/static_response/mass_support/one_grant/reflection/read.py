"""Join measured first-door menus to their reflections and read the same outlet."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
SCHEDULES = ("clock-first", "science-first", "divided")


def reflect(u):
    """Reflect the named six-cycle about station 0, preserving each attached catcher."""
    return (-u) % 6 + 6 * (u >= 6)


def mirror_menu(ready):
    return tuple(reflect(ready[reflect(u)]) for u in range(6))


def follow(history, source):
    trail = [source]
    requested = [[] for row in history]
    issued = [0] * 6
    while (u := trail[-1]) < 6:
        debits = [v for direction, v in history[u] if direction == 1]
        v = debits[issued[u]]
        issued[u] += 1
        requested[u].append((1, v))
        requested[v].append((0, u))
        trail.append(v)
        assert len(trail) < 30
    assert [tuple(row) for row in requested] == history
    return tuple(trail)


def opening_records(raw):
    # The parent routine matches the payer, payee, door and the complete
    # motor turns, then reads the actual catcher count at its science receipt.
    decoded = [
        BASE["book"](words, raw["chart"], raw["ticks"]) for words in raw["books"]
    ]
    assert set(raw["runs"]) == set(SCHEDULES) and raw["ticks"] == 16
    openings = {}
    receiver_words = {}
    for index in range(320):
        singles = []
        for s in range(6):
            paths, dates = [], {}
            for name, ids in raw["runs"].items():
                code = ids[6 * index + s]
                history, date = decoded[code]
                clock_book = raw["books"][code][6]
                assert receiver_words.setdefault((name, date), clock_book) == clock_book
                trace = follow(history, s)
                assert (trace[-1] == 6) == (date is not None)
                paths.append(trace)
                dates[name] = date
            assert len(set(paths)) == 1
            singles.append((paths[0], dates))
        # Six distinct, single-grant preparations of the very same opening.
        key = tuple(path[1] for path, _ in singles)
        assert key not in openings
        openings[key] = (index, singles)
    return openings


def measure(level):
    raw = json.loads(
        gzip.decompress((HERE.parent / f"level{level}.json.gz").read_bytes())
    )
    archive = opening_records(raw)
    qualified = {menu for menu in archive if mirror_menu(menu) in archive}
    assert len(archive) == 320 and len(qualified) == 155
    assert all(mirror_menu(mirror_menu(q)) == q for q in qualified)

    total = Counter()
    first_differences = Counter()
    early = {k: Counter() for k in SCHEDULES}
    dated = defaultdict(Counter)
    direct_pairs = defaultdict(Counter)
    reversed_pairs = defaultdict(Counter)

    def date_at(case, source, schedule):
        return archive[case][1][source][1][schedule]

    direct_examples = []
    for menu in archive:
        mirror = mirror_menu(menu)
        for s in (1, 5):
            direct = (s, 0, 6)
            path, dates = archive[menu][1][s]
            assert (path == direct) == (menu[s] == 0 and menu[0] == 6)
            for sc, deadline in zip(SCHEDULES, (4, 3, 2), strict=True):
                date = dates[sc]
                assert (date is not None and date < deadline) == (path == direct)
                bucket = "qualified" if menu in qualified else "unmatched"
                if bucket == "qualified":
                    dated[sc, s][date] += 1
                early[sc][bucket, s, "all"] += int(date is not None)
                early[sc][bucket, s, "first"] += int(path == direct)
        if menu not in qualified:
            continue
        for s in range(6):
            p, da = archive[menu][1][s]
            q, db = archive[mirror][1][reflect(s)]
            reflected = tuple(map(reflect, p))
            repeated = next(
                (i for i, v in enumerate(reflected[:-1]) if v in reflected[:i]), None
            )
            if repeated is None:
                assert reflected == q
                total["no repeat"] += 1
            else:
                # Both branches have made the same number of payments at each
                # reflected seller up to the first repeated seller. Its second
                # outgoing door is advanced in opposite senses in the comparison.
                assert (
                    reflected[: repeated + 1] == q[: repeated + 1]
                    and reflected[repeated + 1] != q[repeated + 1]
                )
                assert len(q) != len(
                    p
                )  # finite cohort check, independent of the first disagreement proof
                first_differences[repeated + 1] += 1
                total["repeat"] += 1
            total["same exit"] += int(reflected[-1] == q[-1])
            if (
                da["science-first"] is not None
                and db["science-first"] is not None
                and da["science-first"] < db["science-first"]
            ):
                assert s == 0 and (da["science-first"], db["science-first"]) == (3, 5)
                total["shorter double arrival"] += 1
        # These gates use opening jobs alone. No later paid date or capture
        # status is an input to any enrollment.
        if menu[0] == 1 and menu[1] == 0:
            total["centre test"] += 1
            p, da = archive[menu][1][0]
            q, db = archive[mirror][1][0]
            assert p == (0, 1, 0, 6) and q[:4] == (0, 5, 0, 1)
            if menu[5] == 0:
                total["third paid job"] += 1
                assert q == (0, 5, 0, 1, 0, 6)
                direct_examples.append((archive[menu][0], archive[mirror][0]))
            else:
                assert db["science-first"] is None
            for sc in SCHEDULES:
                direct_pairs[sc][da[sc], db[sc]] += 1
        if menu[0] == 6 and menu[1] == 0 and menu[5] != 0:
            total["sign control"] += 1
            for sc in SCHEDULES:
                reversed_pairs[sc][
                    tuple(date_at(menu, s, sc) for s in (1, 5)),
                    tuple(date_at(mirror, s, sc) for s in (1, 5)),
                ] += 1
    assert total == {
        "no repeat": 486,
        "repeat": 444,
        "same exit": 594,
        "shorter double arrival": 9,
        "centre test": 21,
        "third paid job": 9,
        "sign control": 7,
    }
    assert first_differences == {3: 252, 4: 108, 5: 48, 6: 24, 7: 12}
    for sc, short, long, first in zip(
        SCHEDULES, (4, 3, 2), (6, 5, 2), (3, 2, 1), strict=True
    ):
        assert direct_pairs[sc] == {(short, None): 12, (short, long): 9}
        assert reversed_pairs[sc] == {((first, None), (None, first)): 7}
        a, b = dated[sc, 1], dated[sc, 5]
        seen = (set(a) | set(b)) - {None}
        assert (
            sum(max(a[t], b[t]) for t in seen)
            == max(155 - a[None], 155 - b[None])
            == 33
        )
        assert max(a[None], b[None]) == 138 and 138 + 33 == 171
        e = early[sc]
        assert [e["qualified", s, t] for t in ("first", "all") for s in (1, 5)] == [
            16,
            16,
            17,
            33,
        ]
        assert [e["unmatched", s, t] for t in ("first", "all") for s in (1, 5)] == [
            39,
            5,
            39,
            23,
        ]
    assert (145, 33) in direct_examples
    return dict(
        qualified=len(qualified),
        fullMirror=total["no repeat"],
        firstRepeat=total["repeat"],
        early=[early["science-first"]["qualified", s, "first"] for s in (1, 5)],
        final=[early["science-first"]["qualified", s, "all"] for s in (1, 5)],
        centreCohort=total["centre test"],
        both=total["third paid job"],
        reversible=total["sign control"],
        example=[145, 33],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    answer = measure(202)
    assert measure(1) == answer
    print(json.dumps(answer, indent=2))
