"""Read the paid destinations, independently reconstruct shots, and check the clock and bids."""

from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
BASE = F["WORK"]
DECODE = run_path(str(HERE.parent / "timed/read.py"))["decode"]


def setup(d, source, intact):
    target = 30 - source
    workers = set(range(target)) if source < target else set(range(target + 1, 31))
    workers.add(d["sides"][source][0])
    if not intact:
        workers.remove(15)
    return target, workers


def check_bill(d, bill, target, price):
    buyer, refusals, grants, door, payee, receipt = bill
    assert buyer == d["sites"][target] and refusals == [8] * price and grants == price
    other = d["chart"][target][0][door]
    assert payee == d["sites"][other] and d["chart"][other][1][receipt - 3] == target
    assert 0 <= door < 3 and 3 <= receipt < 6


def receiver(d, source, row):
    first, twelfth = row["first"]["book"], row["twelfth"]
    target = 30 - source
    for tape in (first, twelfth["book"]):
        sender, receptor, _ = BASE["read_flight"](tape, d["chart"])
        assert (sender, receptor) == (source, target)
    check_bill(d, twelfth["hit"], target, 1)
    check_bill(d, twelfth["miss"], target, 2)
    assert twelfth["hit"][-3:] == twelfth["miss"][-3:]
    controls = dict(
        motor=twelfth["motor"],
        watch=target,
        chart=d["chart"],
        active=twelfth["active"],
        motor_funds=75,
    )
    ticks = []
    for name in ("fine", "coarse", "quiet"):
        reading = DECODE(
            twelfth["timing"][name], controls, target - (1 if source < target else -1)
        )
        if name == "quiet":
            assert reading is None
        else:
            sender, dest, visits, words, dates = reading
            assert (sender, dest, words) == (source, target, dict(twelfth["book"]))
            (mark,) = dates
            length = sum(count for _, count in visits.values())
            ticks.append(mark)
            assert mark == (length if name == "fine" else (length + 2) // 3)
    return ticks


def million(d, source, intact, row, windows):
    target, workers = setup(d, source, intact)
    chart = [r[0] for r in d["chart"]]
    hands = d["hands"].copy()
    totals = [[0, 0, 0] for _ in row["totals"]]
    dests = bytes.fromhex(row["destinations"])
    assert len(dests) == F["DOSE"]
    hits = []
    # The original intact campaign had both side residents and a working
    # target. Compare full archived words throughout its first 4,096 shots.
    old = d["cases"][f"6/pulse{source - 15:+d}"]["flights"]
    old_visits = {}
    for shot, measured in enumerate(dests, 1):
        u = source
        verify_original = intact and shot <= len(old)
        selected = (
            intact and u != target and measured == target and len(hits) in (0, 11)
        )
        record = verify_original or selected
        if record:
            visits = {}
        while u in workers:
            j = hands[u]
            if record:
                opening, count = visits.get(u, (j, 0))
                visits[u] = (opening, count + 1)
            totals[u][j] += 1
            hands[u] = (j + 1) % 3
            u = chart[u][j]
        assert measured == u
        if verify_original:
            case = old[shot - 1]
            if case not in old_visits:
                old_visits[case] = BASE["read_flight"](d["books"][case], d["chart"])
            assert old_visits[case] == (source, u, visits)
        if u == target:
            hits.append(shot)
            if selected:
                label = "first" if len(hits) == 1 else "twelfth"
                assert BASE["read_flight"](row[label]["book"], d["chart"]) == (
                    source,
                    u,
                    visits,
                )
    assert totals == row["totals"]
    if not intact:
        assert hits == []
        return
    assert len(hits) == len(windows) == 12
    assert all(lo <= n <= hi for n, (lo, hi) in zip(hits, windows, strict=True))
    assert all(b - a == 88226 for a, b in zip(hits, hits[1:]))
    ticks = receiver(d, source, row)
    print(
        d["level"],
        d["sites"][source],
        "to",
        d["sites"][target],
        "first and twelfth",
        hits[0],
        hits[-1],
        "arrivals",
        len(hits),
        "clock bins",
        ticks,
    )


def counted(d, source, workers, hands, launches):
    """Settle a batch to held vacancies. Update the working doors in place."""
    load = [0] * (len(d["sites"]) + 1)
    load[source] = launches
    totals = [[0, 0, 0] for _ in load]
    while any(load[u] for u in workers):
        for u in workers:
            number, load[u] = load[u], 0
            turns, tail = divmod(number, 3)
            for k in range(3):
                j = (hands[u] + k) % 3
                amount = turns + int(k < tail)
                totals[u][j] += amount
                load[d["chart"][u][0][j]] += amount
            hands[u] = (hands[u] + tail) % 3
    return load, totals


def late(d, source, first, row):
    target, workers = setup(d, source, True)
    expected = first + 198949631
    assert expected == first + 2255 * 88226 + 1
    # Stop two shots before the later arrival. Keeping all terminal deposits
    # in absorbing collectors lets us settle the prefix by whole turns.
    hands = d["hands"].copy() + [0]
    load, totals = counted(d, source, workers, hands, expected - 2)
    assert (load[target], hands, totals) == (row["before"], row["hands"], row["totals"])
    assert load[target] == 2255
    for trial, number, price in zip(
        row["readings"], (expected - 1, expected), (2, 1), strict=True
    ):
        u = source
        visits = {}
        while u in workers:
            j = hands[u]
            h, count = visits.get(u, (j, 0))
            visits[u] = h, count + 1
            hands[u] = (j + 1) % 3
            u = d["chart"][u][0][j]
        assert number == trial["ordinal"] and (u == target) == (price == 1)
        assert BASE["read_flight"](trial["book"], d["chart"]) == (source, u, visits)
        check_bill(d, trial["bill"], target, price)
    print(
        d["level"],
        "arrival 2256 at",
        expected,
        "buyer needs 2 grants the shot before and 1 on arrival",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    delayed = json.loads((HERE / "late.json").read_text())
    for level in (3, 202):
        d = F["books"](level)
        records = json.loads(
            gzip.decompress((HERE / f"arrivals{level}.json.gz").read_bytes())
        )
        assert set(records) == {f"{s}/{i}" for s in (9, 21) for i in (0, 1)}
        for source in (9, 21):
            windows = F["forecast"](d, source)
            for intact in (True, False):
                million(d, source, intact, records[f"{source}/{int(intact)}"], windows)
            if windows[0][0] == windows[0][1]:
                late(d, source, windows[0][0], delayed[str(level)])
