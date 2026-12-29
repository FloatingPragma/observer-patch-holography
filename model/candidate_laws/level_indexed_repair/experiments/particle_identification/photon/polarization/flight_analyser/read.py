"""Decode the late-choice experiment using only the local books and physical doors."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1] / "static_response"
SPATIAL = STATIC / "return_spectrum/independent_clock/spatial_work"
UPSTREAM = run_path(str(SPATIAL / "read.py"))
LABELS = (1, 2, 4)
PAIRS = [a | b for a, b in combinations((1, 2, 4, 8, 16), 2)]


def decode(books, chart):
    """Each tuple describes one local event on the named party's own ordinal."""
    records = {}
    payments, receipts = Counter(), Counter()
    for key, words in books.items():
        u = int(key)
        events = []
        counts = [0, 0]
        for byte in bytes.fromhex(words):
            k, labels = byte & 7, byte >> 3
            assert k < 6
            inward = int(k >= 3)
            counts[inward] += 1
            v = chart[key][inward][k % 3]
            assert v is not None
            (receipts if inward else payments)[
                (v, u, labels) if inward else (u, v, labels)
            ] += 1
            events.append((inward, v, labels, counts[inward], byte))
        records[u] = events
    assert payments == receipts
    return records


def menu(menu_rows, ring, chart):
    out = []
    for i, (u, jobs) in enumerate(zip(ring[:6], menu_rows, strict=True)):
        cost = {}
        for step, (price, author, v, issue, receipt, debit, credit) in enumerate(jobs):
            assert u == author and chart[str(u)][0][issue & 7] == v
            assert 3 <= (receipt & 7) < 6 and chart[str(v)][1][(receipt & 7) - 3] == u
            assert issue >> 3 == receipt >> 3
            assert price == int(i != 0) + step and credit >= 1
            assert debit == jobs[0][-2] + step
            cost[v] = price
        assert len(cost) == 3
        out.append(cost[ring[(i - 1) % 6]] - cost[ring[(i + 1) % 6]])
    return out


def check_arm(run, layout, chart, static_path, ring, x, y, on, original_work):
    source, motor = ring[0], ring[6]
    catch, witness = static_path[-1], layout["witness"]
    a, b = LABELS[x], LABELS[y]
    whole = decode(run["books"], chart)
    before = decode(run["beforeChoice"], chart)
    for h, prefix in before.items():
        assert whole[h][: len(prefix)] == prefix
    assert catch not in before and witness not in before
    prepared, fresh = run["ready"]
    assert (prepared["stock"], prepared["labels"], prepared["pages"]) == (1, b, [])
    assert bytes.fromhex(prepared["words"]) == bytes([whole[catch][0][4]])
    assert (fresh["stock"], fresh["labels"], fresh["words"], fresh["pages"]) == (
        0,
        8,
        "",
        [],
    )
    skipped = defaultdict(set)

    def remove(u, event):
        assert event in whole[u] and event not in skipped[u]
        skipped[u].add(event)

    for bank, record, j, jmark in [(x, "source", 0, a), (y, "reference", 1, b)]:
        path = layout["routes"][bank][j]
        assert path[-1] == (motor if j == 0 else catch)
        for (u, v), (au, av, wo, wi, du, cv) in zip(
            zip(path, path[1:]), run[record], strict=True
        ):
            assert (u, v) == (au, av) and wo >> 3 == wi >> 3 == jmark
            debit = (0, v, jmark, du, wo)
            credit = (1, u, jmark, cv, wi)
            remove(u, debit)
            remove(v, credit)
            if j == 0:
                assert debit in before[u] and credit in before[v]
            else:
                assert debit not in before.get(u, []) and credit not in before.get(
                    v, []
                )
    assert [e[0] for e in before[source]].count(0) == int(on)
    ticks = len(run["turns"])
    assert len(run["retires"]) == 3 * ticks
    tips = set(chart[str(motor)][0])
    assert tips == {source, ring[12], ring[13]}
    for i, (v, c, d, stock, sink) in enumerate(run["retires"]):
        assert v in tips and stock >= 1 and sink == i
        e = next(e for e in whole[v] if e[0] == 1 and e[3] == c)
        assert e[1:3] == (motor, a)
        remove(v, e)
        assert sum(not w[0] for w in whole[v][: c + d]) == d
    assert all(
        {v for v, *_ in run["retires"][j : j + 3]} == tips
        for j in range(0, 3 * ticks, 3)
    )
    for e in whole[motor]:
        if not e[0]:
            assert e[1] in tips and e[2] == a
            remove(motor, e)
    assert sum(e[0] == 0 for e in whole[motor]) == 3 * ticks
    measured_dates = []
    local_ticks = 0
    for inward, v, mark, _, _ in whole[source]:
        if inward and v == motor:
            local_ticks += 1
        elif not inward:
            measured_dates.append(local_ticks)
    assert measured_dates == run["dates"]
    if on:
        assert measured_dates == [1, 4] and run["stock"] == [1, 1]
        assert len(whole[catch]) == 3 and len(whole[witness]) == 1
        assert whole[catch][0][:4] == (1, layout["routes"][y][1][-2], b, 1)
        assert whole[catch][1][:4] == (1, static_path[-2], a, 2)
        assert whole[catch][2][:4] == (0, witness, a | b, 1)
        assert whole[witness][0][:4] == (1, catch, a | b, 1)
        cert = [[PAIRS.index(a | b), 2, catch]] if a != b else []
        assert run["catcherPages"] == cert
        expected_at_witness = cert if a != b else [[PAIRS.index(8 | a), 1, witness]]
        assert run["witnessPages"] == expected_at_witness
        expected = defaultdict(list)
        for u, v in zip(static_path, static_path[1:]):
            expected[u].append((0, v, a))
            expected[v].append((1, u, a))
        expected[catch].append((0, witness, a | b))
        expected[witness].append((1, catch, a | b))
        pre, post = [menu(run["prices"][str(i)], ring, chart) for i in range(2)]
        assert [v - u for u, v in zip(pre, post)] == original_work
    else:
        assert (
            measured_dates == []
            and run["stock"] == [1, 0]
            and ticks == 12
            and not run["prices"]
        )
        assert whole[catch][0][:4] == (1, layout["routes"][y][1][-2], b, 1)
        assert len(whole[catch]) == 1 and witness not in whole
        assert not run["catcherPages"] and not run["witnessPages"]
        expected = defaultdict(list)
    for u in set(whole) | set(expected):
        measured = [e[:3] for e in whole.get(u, []) if e not in skipped[u]]
        assert measured == expected[u]
    return (whole[catch][1][2], bool(run["catcherPages"])) if on else None


def main():
    sets = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    layouts = json.loads((HERE / "layouts.json").read_text())
    assert (
        set(sets)
        == set(layouts)
        == {f"{level}/{shot}" for level in (1, 202) for shot in (22, 152)}
    )
    for level in (1, 202):
        filename = "small.json.gz" if level == 1 else "books.json.gz"
        static = json.loads(gzip.decompress((STATIC / filename).read_bytes()))
        raw_work = json.loads(
            gzip.decompress((SPATIAL / f"level{level}.json.gz").read_bytes())
        )
        ring = static["sites"]
        pathset = UPSTREAM["READ_PATHS"](filename)[0]["far/0"]
        for shot in (22, 152):
            path = [ring[i] for i in pathset[shot]]
            baseline = raw_work[f"{shot}/native"]["gates"]
            old_table = UPSTREAM["chart"](static, False)
            old_profiles = [
                UPSTREAM["prices"](baseline[str(i)]["prices"], old_table)
                for i in range(2)
            ]
            work = [v - u for u, v in zip(*old_profiles)]
            key = f"{level}/{shot}"
            layout = layouts[key]
            chart = sets[key]["chart"]
            trials = sets[key]["cases"]
            sides = [{u for pair in layout["routes"] for u in pair[i]} for i in (0, 1)]
            roots = {pair[0][0] for pair in layout["routes"]}
            assert (
                len(roots) == 3
                and sides[0] & sides[1] == roots
                and set(ring[:12]) & (sides[0] | sides[1]) == {ring[6]}
            )
            assert layout["witness"] not in set(path) | sides[0] | sides[1]
            assert len({p[1][-2] for p in layout["routes"]}) == 1
            assert set(trials) == {
                f"{x}/{y}/on" for x, y in product(range(3), repeat=2)
            } | {f"{x}/{x}/off" for x in range(3)}
            outcomes = {}
            for name, run in trials.items():
                xs, ys, state = name.split("/")
                x, y = int(xs), int(ys)
                result = check_arm(
                    run, layout, chart, path, ring, x, y, state == "on", work
                )
                if result is not None:
                    outcomes[x, y] = result
            for x in range(3):
                assert all(
                    trials[f"{x}/{y}/on"]["beforeChoice"]
                    == trials[f"{x}/0/on"]["beforeChoice"]
                    for y in range(3)
                )
            for y in range(3):
                assert all(
                    trials[f"{x}/{y}/on"]["ready"] == trials[f"0/{y}/on"]["ready"]
                    for x in range(3)
                )
                assert sum(outcomes[x, y][0] == LABELS[x] for x in range(3)) == 3
            hit = sum(not outcomes[x, x][1] for x in range(3))
            reject = sum(outcomes[x, y][1] for x, y in outcomes if x != y)
            assert (F(hit, 3) + F(reject, 6)) / 2 == 1 > F(7, 8)
            print(
                f"Level {level}, flight {shot}: {len(path) - 1} contacts to {path[-1]}, 3/3 common-reference decodes, late-choice score 1, three-tick work change {work}."
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
