"""Infer each home’s purchases and each exit count from the central account."""
from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
QUERY = run_path(str(HERE.parent / "read.py"))
GEOMETRY = QUERY["GEOMETRY"]
SITES = tuple(QUERY["SITES"])


def decode(panel, before, centre, after):
    """Only 0’s local words enter. before and after are restoring queries."""
    opening = QUERY["previous_doors"](before, panel)
    closing = QUERY["previous_doors"](after, panel)
    assert opening is not None and closing is not None
    sends, returns = Counter(), Counter()
    centre_phase = opening[0]
    for op in centre:
        if op < 3:
            centre_phase = (centre_phase + 1) % 3
            assert centre_phase == op
            sends[panel["doors"]["0"][op]] += 1
        else:
            assert op < 6
            returns[panel["incoming"]["0"][op - 3]] += 1
    assert centre_phase == closing[0]
    funding = {0: sends.total() - returns.total()}
    exits = Counter()
    for i, home in enumerate(SITES[1:], 1):
        doors = panel["doors"][str(home)]
        return_door = doors.index(0)
        assert doors.count(0) == 1 and doors.count(panel["sink"]) == 2
        remainder = (closing[i] - opening[i]) % 3
        tail = {(opening[i] + j + 1) % 3 for j in range(remainder)}
        turns = returns[home] - int(return_door in tail)
        assert turns >= 0
        issues = 3 * turns + remainder
        funding[home] = issues - sends[home]
        for door, peer in enumerate(doors):
            if peer == panel["sink"]:
                total = turns + int(door in tail)
                if total:
                    exits[home, door] = total
    assert min(funding.values()) >= 0 and sum(funding.values()) == exits.total()
    return Counter({home: n for home, n in funding.items() if n}), exits, closing


def central_window(bank, first, last):
    """Read only two externally delimited local endpoints; omit all internal cuts."""
    start = bank["cuts"][first - 1][0] if first else 0
    stop = bank["cuts"][last - 1][0] if last else 0
    return bytes.fromhex(bank["books"][0][2*start:2*stop])


def single(panel, before, result):
    """One extra unit at clearance leaves exactly one active payer at a time."""
    funding, exits, closing = result
    assert funding.total() == exits.total() == 1
    phases = dict(zip(SITES, QUERY["previous_doors"](before, panel), strict=True))
    home = next(iter(funding))
    route = []
    seen = set()
    while (home, tuple(phases.values())) not in seen:
        seen.add((home, tuple(phases.values())))
        route.append(home)
        door = phases[home] = (phases[home] + 1) % 3
        peer = panel["doors"][str(home)][door]
        if peer == panel["sink"]:
            assert (home, door) == next(iter(exits)) and tuple(phases.values()) == closing
            return route, (home, door), closing
        home = peer
    raise AssertionError("The inferred single unit failed to clear.")


def grouped(panel, bank, warm):
    last = len(bank["cuts"]) - 6
    words = (central_window(bank, warm, warm + 6), central_window(bank, warm + 6, last),
             central_window(bank, last, last + 6))
    funded, exits, closing = decode(panel, *words)
    # Reveal the private books only after the centre's estimates are complete.
    audit = list(GEOMETRY["routes"](panel, bank))
    science = audit[warm+6:last]
    # Check each inferred modular-clock increment against the owner's book.
    clocks = Counter(panel["doors"]["0"][op] if op < 3 else 0 for op in words[1])
    for i, home in enumerate(SITES):
        low, high = bank["cuts"][warm+5][i], bank["cuts"][last-1][i]
        private = bytes.fromhex(bank["books"][i][2*low:2*high])
        assert clocks[home] == sum(op >= 3 for op in private)
    assert funded == Counter(route[0] for route, _, _ in science)
    assert exits == Counter(mark for _, mark, _ in science)
    assert closing == audit[last-1][2] == audit[-1][2]
    return words, science, (funded, exits, closing)


def regional_drives(panel, data, first_science, warm):
    for name, bank in data.items():
        original = QUERY["read_book"](HERE.parents[1] / f"{name}-books.json.gz")
        audit = list(GEOMETRY["routes"](panel, original))[warm:]
        before = first_science[0]
        blind = []
        for index in range(len(audit)):
            j = warm + 7*index
            centre = central_window(bank, j, j+1)
            after = central_window(bank, j+1, j+7)
            record = single(panel, before, decode(panel, before, centre, after))
            if index == 0:
                assert centre == first_science[1] and after == first_science[2]
            blind.append(record)
            before = after
        assert blind == audit
        census = Counter()
        for route, (terminal, side), closing in blind:
            payer = route[0]
            if terminal == 33:
                census[side, payer, GEOMETRY["bond_mask"](closing, panel)] += 1
        signs = GEOMETRY["signed_spokes"](panel, blind)
        for side in (0, 1):
            counts = Counter({(u, m): n for (d, u, m), n in census.items() if d == side})
            GEOMETRY["source_resolved"](counts, signs)
        print(f"{name}: {len(blind)} signed source, numbered outlet and four-door records;"
              f" both donor-resolved area tables recovered ({census.total()} marked purchases).")


def main():
    panel = QUERY["PLAN"]["census"]()[0]
    warm = len(QUERY["PLAN"]["F"]["F"]["LAB"]["WARM"])
    banks = QUERY["read_book"](HERE / "grouped-books.json.gz")
    forecast = json.loads((HERE / "forecast.json").read_text())["cases"]
    assert banks.keys() == forecast.keys()
    counted = []
    for key, bank in banks.items():
        words, science, result = grouped(panel, bank, warm)
        donors = tuple(route[0] for route, _, _ in science)
        # Check the published forecast after completing the blind reading.
        case = forecast[key]
        assert list(donors) == case["donors"]
        assert [word.hex() for word in words] == [case[k] for k in ("initialQuery","interval","finalQuery")]
        assert list(QUERY["previous_doors"](words[0], panel)) == case["lastBefore"]
        funding, _, closing = result
        assert list(closing) == case["lastAfter"]
        assert [funding[u] for u in SITES] == case["purchases"] and funding[0] == case["centreFunding"]
        counts = Counter(u for route, _, _ in science for u in route)
        assert [counts[u] for u in SITES] == case["issues"]
        counted.append((key, donors, words, result))
    first = next(words for _, donors, words, _ in counted if donors == (0,))
    # Independent preparation reads the opening of both original drives.
    assert all(words[0] == first[0] for _, _, words, _ in counted)
    silent = [next((w, r) for _, d, w, r in counted if d == seq)
              for seq in ((7,33), (33,7))]
    assert silent[0] == silent[1] and silent[0][0][1] == b""
    assert max(result[0].total() for _, _, _, result in counted) > 12
    print(f"{len(banks)} grouped windows agree with independent private books;"
          " swapped silent purchases have identical complete central words.")
    data = QUERY["read_book"](HERE.parent / "books.json.gz")
    regional_drives(panel, data["drives"], first, warm)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
