"""Check pilot subtraction, held clock transfers and the independent flight ruler."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "impulse_cycle" / "read.py"))
signed, load = R["signed"], R["load"]
PILOTS = {1950: 1945, 1947: 1930, 417: 422}
STORES = (1603, 189)


def strip(pages):
    logs, _ = signed(pages, False)
    plain, dates = {}, {}
    for h, log in logs.items():
        if h in PILOTS.values():
            assert len(log) == 108
            assert all(s == "out" and t == 0 for s, _, t in log)
            assert Counter(v for _, v, _ in log) == {p: 36 for p in R["P"]["peers"](h)}
            continue
        times, words = [], bytearray()
        marks = 0
        for letter, (side, v, tag) in zip(
            bytes.fromhex(pages[str(h)]), log, strict=True
        ):
            if v in PILOTS.values():
                assert side == "in" and not tag
                marks += 1
            else:
                words.append(letter)
                times.append(marks)
        if words:
            plain[str(h)] = words.hex()
        if h in PILOTS:
            assert marks == 36 and sum(v == PILOTS[h] for _, v, _ in log) == 36
            dates[h] = times
    assert dates.keys() == PILOTS.keys()
    return plain, dates


def price(rows, site):
    answers = []
    for row in rows:
        logs, _ = signed(row, False)
        moves = [h for h, page in logs.items() for side, _, _ in page if side == "out"]
        assert moves in ([], [site])
        answers.append(bool(moves))
    assert answers[0] is False and answers[2] is True
    return answers.index(True)


def clock_readings(books):
    old = load(HERE.parent / "impulse_cycle" / "lead.json.gz")
    regional = load(HERE.parent / "regional_work" / "source-first.json.gz")
    paths, times, messages = {}, {}, {}
    for key, row in books.items():
        sector, mask, target = map(int, key.split("/"))
        prices = [price(row["bids"][str(u)], u) for u in STORES]
        assert prices == [2 - ((mask >> i) & 1) for i in range(2)]
        if sector == 4 and target == 1603:
            for width in ("2", "3"):
                assert row["bids"] == regional[width][str(mask)]["bid"]
        commands, _ = signed(row["commands"], False)
        assert [v for s, v, _ in commands.get(164, []) if s == "out"] == (
            [] if target == 1603 else [1603, 167]
        )
        assert not strip(row["quiet"])[0]
        bare = row["shots"]["0"]
        path = R["free_path"](bare, 1950)
        hit = path.index(target)
        assert path[hit - 1] == 164 and not set(STORES).intersection(path[:hit])
        if target == 1603 and mask in (2, 3):
            source = "vacant" if mask == 2 else "direct"
            assert (
                R["free_path"](old[f"{sector}/{source}/160/0"], 1950)[: len(path)]
                == path
            )
        returned = prices[STORES.index(target)] == 1
        assert path[-1] == (1950 if returned else target)
        assert path.count(1950) == 1 + int(returned)
        if returned:
            assert path[hit + 1] == (1624 if target == 1603 else 178)
            paths[key] = path
        else:
            assert hit == len(path) - 1
        previous = None
        for t in (2, 5, 8):
            plain, dates = strip(row["shots"][str(t)])
            assert plain == bare
            assert dates[1950][0] == t and len(dates[1950]) == 1 + int(returned)
            assert len(dates[1947]) == len(dates[417]) == 2
            relative = {h: tuple(i - t for i in row) for h, row in dates.items()}
            if previous is not None:
                assert relative == previous
            previous = relative
            # The offset between relay readings is independent of pilot origin.
            assert dates[417][0] - dates[1947][0] == (11 if sector == 4 else 7)
            if returned:
                elapsed = dates[1950][1] - t
                assert elapsed == (23 if sector == 4 else 19) + int(target == 189)
                assert 2 * elapsed == len(path) - 1
                times[key] = elapsed
        messages[sector, mask, target] = (returned, previous)
    for sector in (2, 4):
        for target in STORES:
            for mask in range(4):
                assert (
                    messages[sector, mask, target]
                    == messages[sector, mask ^ (2 if target == 1603 else 1), target]
                )
        assert (
            len({tuple(messages[sector, m, h][0] for h in STORES) for m in range(4)})
            == 4
        )
    assert len(books) == 16 and len(times) == 8
    return paths, times


def length_interval(columns, path, dose):
    assert not columns[f"{dose}/None"]
    issues = {}
    for buyer in set(path):
        log, _ = signed(columns[f"{dose}/{buyer}"], False)
        issues[buyer] = Counter(
            h for h, page in log.items() for s, _, _ in page if s == "out"
        )
    # Enclose the sum by directed rounding of each square root.
    scale = 10**12
    lower = 0
    for a, b in pairwise(path):
        square = Fraction(
            issues[a][a] + issues[b][b] - issues[a][b] - issues[b][a], 3 * dose
        )
        assert square > 0
        lower += isqrt(square.numerator * scale**2 // square.denominator)
    return Fraction(lower, scale), Fraction(lower + len(path) - 1, scale)


def local_reference(paths, times, wide):
    records = load(HERE / "aperture.json.gz")
    assert len(records) == 16
    lengths = {}
    for key, row in records.items():
        assert R["free_path"](row["command"], 1947) == [1947, 1940]
        assert not strip(row["off"])[0]
        plain, dates = strip(row["local"])
        assert R["free_path"](plain, 1950) == [1950, 1947, 1950]
        assert dates[1950] == [2, 3]
        if key in paths:
            assert (len(paths[key]) - 1) * (
                dates[1950][1] - dates[1950][0]
            ) == 2 * times[key]
            lengths[key] = length_interval(row["route"], paths[key], 384)
        else:
            assert "route" not in row
    ref = "4/3/1603"
    for key, (a, b) in sorted(lengths.items()):
        assert (
            times[key] - 2
            < 23 * a / wide[ref][1]
            < 23 * b / wide[ref][0]
            < times[key] - 1
        )
        assert times[key] - Fraction(1, 1000) < 23 * a / lengths[ref][1]
        assert 23 * b / lengths[ref][0] < times[key] + Fraction(1, 1000)
        print(
            "Narrow",
            key,
            "wide conversion",
            float(23 * a / wide[ref][1]),
            "recalibrated",
            float(23 * a / lengths[ref][1]),
        )


def main():
    paths, times = clock_readings(load(HERE / "clocks.json.gz"))
    data = load(HERE / "survey.json.gz")
    assert paths.keys() == data.keys()
    print("48 timed exposures match the unclocked science receipts, 16 quiet controls.")
    for dose in (96, 384):
        lengths = {k: length_interval(data[k], path, dose) for k, path in paths.items()}
        ref = "4/3/1603"
        low, high = lengths[ref]
        for sector in (2, 4):
            a, b = lengths[f"{sector}/3/1603"]
            x, y = lengths[f"{sector}/3/189"]
            assert (
                Fraction(99, 100)
                < 23 * (x - b) / high
                < 23 * (y - a) / low
                < Fraction(101, 100)
            )
        for key, (a, b) in sorted(lengths.items()):
            predicted = (times[ref] * a / high, times[ref] * b / low)
            lo, hi = (x - times[key] for x in predicted)
            if key != ref:
                assert lo * hi > 0
                assert max(abs(lo), abs(hi)) < Fraction(21 if dose == 96 else 11, 1000)
            print(
                dose,
                key,
                "measured",
                times[key],
                "length",
                round(float(a), 7),
                "predicted",
                round(float(predicted[0]), 7),
                "residual",
                round(float(lo), 7),
            )
    local_reference(paths, times, lengths)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
