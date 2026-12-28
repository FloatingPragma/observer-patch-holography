"""Check the held one-door intervention against its exact unprimed controls."""

from collections import Counter
from itertools import product
import sys

from returns import BACK, FINISH, GRID, HERE, LAUNCHER, packet, trail
from read import calibrate, read_meter, verify


def check():
    original = packet(HERE / "books.json.gz")
    d = packet(HERE / "held.json.gz")
    for k in ("support", "sites", "paths", "outlets"):
        assert d[k] == original[k]
    q, offsets = calibrate(d)
    assert (q, offsets) == calibrate(original)
    direct, prime = 32670725, 32670748
    assert direct not in q and prime not in q
    assert set(d["parked"]) == set(original["parked"]) - {direct}
    for r, roster in enumerate(d["rosters"]):
        for key, record in roster.items():
            if key in original["rosters"][r]:
                assert record == original["rosters"][r][key]
    grid = {s for row in GRID[1:] for s in row}
    outcomes = {}
    counts = Counter()
    assert len(d["cases"]) == 40
    for r, x, m in product(range(2), range(2), range(5)):
        key = f"{r}/{x}/{m}"
        control = original["cases"][key]
        roster = d["rosters"][r]
        for fill in (direct, prime):
            trial = d["cases"][f"{key}/{fill}"]
            ready, last = Counter(d["parked"]), {}
            setup = trial["setup"]
            assert setup["grants"] == [*control["setup"]["grants"], fill]
            assert set(trial["shots"]) == {"blank", *map(str, grid)}
            sent, _ = verify(setup, roster, ready, last)
            reference = Counter(original["parked"])
            earlier, _ = verify(control["setup"], original["rosters"][r], reference, {})
            assert ready == reference and ready[direct] == 1
            assert sent == earlier + Counter({(prime, direct, 0): int(fill == prime)})
            if fill == prime:
                assert sent[prime, direct, 0] == 1
            for name, shot in trial["shots"].items():
                baseline = control["shots"][name]
                if fill == direct:
                    assert shot == baseline
                stock, hands = ready.copy(), last.copy()
                verify(shot["flight"], roster, stock, hands)
                assert all(stock[u] == 1 for u in d["sites"])
                verify(shot["probe"], roster, stock, hands)
                reading = read_meter(shot["probe"], offsets)
                assert reading == read_meter(baseline["probe"], offsets)
                if name == "blank":
                    assert shot["flight"] == dict(grants=[], books={}) and reading == 0
                    counts["blanks"] += 1
                    continue
                s = int(name)
                assert shot["flight"]["grants"] == [s]
                assert reading == q.get(s, 0)
                path, ticks = trail(shot["flight"], roster, ready)
                outcomes[r, x, m, fill, s] = path[-1]
                if fill == direct:
                    continue
                prior, _ = trail(baseline["flight"], roster, ready)
                via_positive = s in GRID[1] and (s != LAUNCHER or x == 1)
                if via_positive and m in (1, 2, 3):
                    assert prior[-len(FINISH[1]) :] == FINISH[1]
                    common = prior[: -len(FINISH[1])]
                    assert prime not in common and common[-len(BACK) :] == BACK
                    assert path == common + FINISH[0]
                    assert ticks[prime] == 1 and ticks[direct] == 2
                    counts["changed"] += 1
                else:
                    assert shot["flight"] == baseline["flight"]
                    assert path == prior and prime not in path
                    counts["unchanged"] += 1
    for r, m in product(range(2), (1, 2, 3)):
        assert {
            outcomes[r, x, m, f, LAUNCHER]
            for x, f in product(range(2), (direct, prime))
        } == {row[-1] for row in FINISH}
    assert counts == {"changed": 30, "unchanged": 90, "blanks": 40}
    print(dict(counts), "All three work witnesses at the same +1 launcher.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    check()
