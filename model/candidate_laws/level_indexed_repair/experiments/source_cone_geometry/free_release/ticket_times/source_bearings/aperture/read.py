"""Replay local door calibrations, predictions and signed approaches without the simulator."""

from collections import Counter
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "read.py"))
D, load = SOURCE["D"], SOURCE["load"]
PAIR = list(combinations(range(5), 2))


def sides(book):
    return SOURCE["directions"](book["words"])


def calibrate(target, panel, roster):
    middle = panel["middle"]
    ports = {}
    for flank in panel["flanks"]:
        book = panel["cal"][str(flank)]
        local, _, marks = D["ordered"](book["words"], roster)
        first = next(t for t in local[middle] if t[1] == middle)
        assert first == (flank, middle, 1) and marks[first] == 16
        code = next(
            q % 8 for q in bytes.fromhex(book["words"][str(middle)]) if q % 8 >= 3
        )
        assert roster[str(middle)]["incoming"][code - 3] == flank
        assert code not in ports
        ports[code] = flank
    assert target not in ports.values()
    return ports


def forecasts(middle, initial, path, charge, roster):
    """Read this observer's ready door upon each receipt, before the next payment."""
    hand, stock, credit, _ = initial
    predictions = []
    doors = roster[str(middle)]["doors"]
    for i, (u, v, _) in enumerate(path):
        if u == middle:
            assert stock >= 2 and doors[hand] == v
            stock -= 1
            hand = (hand + 1) % 3
        if v == middle:
            stock += 1
            credit += 1
            predicted = doors[hand] if stock >= 2 else None
            if i + 1 == len(path):
                assert predicted is None
            else:
                assert path[i + 1][:2] == (middle, predicted)
            predictions.append((u, credit, predicted))
    assert credit == initial[2] + len(charge)
    return predictions


def tagged(caller, result, roster, drains, flanks, inks, target, plain):
    path = D["flight"](caller, result, roster, drains)
    assert [(u, v, 0) for u, v, _ in path] == plain
    mask = 16
    markers = dict(zip(flanks, inks, strict=True))
    first = None
    for u, v, mark in path:
        mask |= markers.get(u, 0)
        assert mark == mask
        if v == target:
            assert first is None
            first = mask
    return first


def first_page(target, trace, tags, starts):
    """Reconstruct each page write and copy at actual ticket endpoints until reception."""
    masks = Counter(tags)
    pages = {}
    clocks = Counter({int(h): date for h, date in starts.items()})
    for u, v, mark in trace:
        assert masks[u] == mark
        clocks[v] += 1
        before = masks[v]
        masks[v] |= mark
        dest = pages.setdefault(v, {})
        if masks[v] != before and masks[v].bit_count() == 2:
            pair = tuple(i for i in range(5) if masks[v] & (1 << i))
            dest[PAIR.index(pair)] = (v, clocks[v])
        for pair, original in pages.get(u, {}).items():
            dest.setdefault(pair, original)
        if v == target:
            return [clocks[v], [[pair, *value] for pair, value in sorted(dest.items())]]
    return None


def check_pages(
    b, target, middle, flanks, new, plain_readings, arm, roster, drains, counts
):
    left, right = flanks
    for key, row in new["trials"].items():
        caller_name, mode = key.split("/")
        caller = int(caller_name)
        bits = (1, 2) if mode == "normal" else (2, 1)
        tags = {left: bits[0], right: bits[1], middle: 4, target: 8}
        trace = D["flight"](caller, row["book"], roster, drains)
        predicted = first_page(target, trace, tags, new["starts"])
        assert predicted == row["first"]
        if caller in plain_readings:
            assert sides(row["book"]) == sides(plain_readings[caller])
        should_arrive = arm == "B3" or (target == b and caller == 29)
        assert should_arrive == (predicted is not None)
        if predicted is None:
            counts["no page trial arrival"] += 1
            continue
        at, [entry] = predicted
        pair, author, date = entry
        flank = right if caller == (29 if target == b else 7) else left
        bit = tags[flank]
        assert (pair, author) == (PAIR.index((bit.bit_length() - 1, 2)), middle)
        stamp = (3 if target == b else 2) if arm == "B3" else 1
        assert at == (3 if target == b and arm == "B3" else 1) and date == stamp
        counts["delivered ordered page"] += 1


def main():
    data = load(HERE / "books.json.gz")
    cards = load(HERE / "pages.json.gz")
    prior = load(SOURCE["DETECT"] / "books.json.gz")
    b, c = data["homes"]
    assert cards["homes"] == prior["homes"] == data["homes"]
    assert (
        set(cards["rows"])
        == set(data["rows"])
        == {"B3/0", "B3/115", "B3/23", "C3/0", "blank/0"}
    )
    assert data["drains"] == cards["drains"] == []
    roster = data["roster"]
    assert all(
        cards["roster"][k] == v for k, v in roster.items() if k in cards["roster"]
    )
    counts = Counter()
    for key, row in data["rows"].items():
        arm, guide = key.split("/")
        original = prior["rows"][arm]["trials"]["None" if guide == "0" else guide]
        for t, panel in row["panels"].items():
            target, middle = int(t), panel["middle"]
            flanks = panel["flanks"]
            assert (middle, flanks) == ((30, [27, 29]) if target == b else (2, [b, 7]))
            accepted = calibrate(target, panel, roster)
            counts["direct flank calibrations"] += len(accepted)
            plain_readings = {}
            observed = []
            for h, flight in row["flights"].items():
                caller = int(h)
                plain = flight["plain"]
                plain_readings[caller] = plain
                trace = D["flight"](caller, plain, roster, [])
                assert sides(plain) == sides(original["probes"][h]["signal"])
                charges = [w for w in sides(plain).get(str(middle), []) if w >= 3]
                seen = forecasts(
                    middle, row["local"][str(middle)], trace, charges, roster
                )
                assert [accepted[gate] for gate in charges] == [f for f, _, _ in seen]
                expected = []
                if arm == "B3":
                    first_input = (27 if caller == 20 else 29) if target == b else b
                    opened = 3 if target == b else 2
                    expected = [
                        (first_input, opened, flanks[1]),
                        (flanks[1], opened + 1, target),
                    ]
                elif target == b and caller == 29:
                    expected = [(29, 1, target)]
                assert expected == seen
                counts["next payment to detector"] += sum(
                    v == target for _, _, v in seen
                )
                counts["next payment elsewhere"] += sum(v != target for _, _, v in seen)
                masks = []
                for name, bits in (("normal", (1, 2)), ("exchanged", (2, 1))):
                    assert sides(flight[t][name]) == sides(plain)
                    masks.append(
                        tagged(
                            caller,
                            flight[t][name],
                            roster,
                            [],
                            flanks,
                            bits,
                            target,
                            trace,
                        )
                    )
                should_hit = bool(seen)
                assert masks == (
                    [18, 17]
                    if should_hit and target == b and caller == 29
                    else [19, 19]
                    if should_hit
                    else [None, None]
                )
                if should_hit:
                    observed.append((caller, seen[-1][0]))
            price = D["prices"](original["before"], [target], roster)[0]
            assert panel["bid"] == price
            shots = {}
            for amount, spec in panel["reverse"].items():
                reverse = D["flight"](target, spec, roster, [])
                assert bool(reverse) == (int(amount) == price)
                shots[int(amount)] = [(u, v) for u, v, mark in reverse if mark == 16]
                assert len(shots[int(amount)]) == len(reverse)
            edges = shots[price]
            for caller, flank in observed:
                opposite = [(target, middle), (middle, flank)]
                assert edges[:2] != opposite
                counts["tested initial reverse"] += 1
                counts["later reverse"] += any(
                    edges[i : i + 2] == opposite for i in range(1, len(edges))
                )
            check_pages(
                b,
                target,
                middle,
                flanks,
                cards["rows"][key][t],
                plain_readings,
                arm,
                cards["roster"],
                [],
                counts,
            )
        print(
            key,
            "calibrated both relays and checked every signed approach, reversed launch and first-receipt page",
        )
    assert (
        counts["next payment to detector"] == 14
        and counts["next payment elsewhere"] == 12
    )
    assert counts["tested initial reverse"] == 14 and counts["later reverse"] == 0
    assert counts["direct flank calibrations"] == 20
    assert (
        counts["delivered ordered page"] == 46 and counts["no page trial arrival"] == 24
    )
    print(dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
