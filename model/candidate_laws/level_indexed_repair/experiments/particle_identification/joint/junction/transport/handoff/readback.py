"""Cross-check the oriented one-payment comparison with two task prices."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
TRANSFER = HERE.parents[3] / "charge/transfer"
sys.path.insert(0, str(TRANSFER))
from check import book, calibrate, panel  # noqa: E402


def movements(trial, roster):
    sent, heard = Counter(), Counter()
    for name, raw in trial["books"].items():
        u = int(name)
        doors, payers = roster[name]
        for word in bytes.fromhex(raw):
            assert word < 6
            if word < 3:
                v = doors[word]
                if v // 2 % 257 != 139:
                    sent[u, v] += 1
            else:
                heard[payers[word - 3], u] += 1
    assert sent == heard
    return sent


def prices(challenges, roster, u, s, traffic):
    costs, once, twice = challenges
    credits = Counter()
    for (_, v), count in traffic.items():
        credits[v] += count
    observed = panel(costs, roster, traffic, credits)
    assert set(observed) == {u}
    assert once["grants"] == [s] and twice["grants"] == [s, s]
    first = movements(once, roster)[s, u]
    assert first in (0, 1) and movements(twice, roster)[s, u] == 1
    return *observed[u], first


def audit():
    data = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(data).hexdigest() == "25fe89f4f82087d9fed86025b0300a6279e956931b47be679c3e83f4d5c9d400"
    records = json.loads(data)
    reference = book(TRANSFER.parent / "books.json.gz")
    q, offsets = calibrate(reference)
    trials = set()
    for priority, u, s, arms in records["cases"]:
        roster = records["rosters"][priority]
        for site in (u, s):
            assert roster[str(site)] == reference["rosters"][priority][str(site)]
        doors = roster[str(u)][0]
        assert s in q and u not in q
        h = doors.index(s)
        step = (h + 1) % 3
        t = doors[step]
        readings = []
        for before, paid, after in arms:
            assert paid["grants"] == [u]
            initial = prices(before, roster, u, s, Counter())
            sent = movements(paid, roster)
            final = prices(after, roster, u, s, sent)
            readings.append((initial, sent, final))
        full, advanced, same, turned = readings
        assert full == ((1, h, 0), {(u, s): 1}, (1, step, 1))
        assert advanced == ((0, step, 0), {}, (1, step, 0))
        assert same == ((0, h, 0), {}, (1, h, 0))
        assert turned == ((1, step, 0), {(u, t): 1}, (1, (step + 1) % 3, 0))

        def contrast(control, cut):
            n, door, target = full[cut]
            m, side, baseline = control[cut]
            sign = (offsets[u][door] - offsets[u][side]) % 3
            return (n - m, sign), (target - baseline, q[s] * (target - baseline))

        assert contrast(advanced, 0) == ((1, q[s]), (0, 0))
        assert contrast(advanced, 2) == ((0, 0), (1, q[s]))
        assert contrast(same, 0) == ((1, 0), (0, 0))
        assert contrast(same, 2) == ((0, -q[s] % 3), (1, q[s]))
        trials.add((priority, u, s))
    assert len(trials) == len(records["cases"]) == 210
    assert trials == {(p, u, s) for p in (0, 1) for s in q
                      for u in reference["rosters"][p][str(s)][0] if u in offsets}
    return len(trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit(), "positive comparisons and controls")
