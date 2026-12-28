"""Test all measured shutter fractions against the independent open training books."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from forecast import GATES, SHUTTERS, forecasts, measurements, site_books  # noqa: E402
from read_beams import CHAIN, book, incidence, load  # noqa: E402


def read_window(state, raw, caller, hold, dose):
    words = book(raw)
    events, _, _, issued, got, _, _ = incidence(state, words)
    assert issued.keys() == got.keys()
    firing = {
        h: Counter(byte & 7 for byte in words.get(h, b"") if byte & 7 < 3)
        for h in CHAIN
    }
    assert not firing[hold]
    for h in set(CHAIN) - {hold}:
        assert firing[h][0] == firing[h][1] == firing[h][2]
        assert sum(firing[h].values()) == sum(
            (byte & 7) >= 3 for byte in words.get(h, b"")
        )
    entering = sorted(
        t for t, idx in got.items() if t[0] == caller and events[idx][0] in CHAIN
    )
    assert len(entering) == dose and sum(t[0] == caller for t in issued) == 3 * dose
    consumed, counts = set(), Counter()
    first_stop = None
    for n, t in enumerate(entering, 1):
        start = t
        while True:
            assert t not in consumed
            consumed.add(t)
            idx = got[t]
            h = events[idx][0]
            if h == hold or h not in CHAIN:
                counts[h] += 1
                break
            following = events[idx + 1]
            assert (
                following[0] == h
                and following[1] == events[idx][1] + 1
                and following[3] < 3
            )
            t = following[4]
            assert issued[t] == idx + 1
        if h == hold and first_stop is None:
            first_stop = dict(
                shot=n,
                entered=start,
                launch=events[issued[start]][:3],
                caught=t,
                paid=events[issued[t]][:3],
                arrival=events[got[t]][:3],
            )
    assert consumed == set(entering) | {t for t in issued if t[0] in CHAIN}
    # Compare local entry dates, and independently count all actual receipts at the shutter.
    closed = state[hold]["credit"] + sum((b & 7) >= 3 for b in words.get(hold, b""))
    assert closed - state[hold]["credit"] == counts[hold] and first_stop
    return counts, first_stop, [state[hold]["credit"], closed]


def verify():
    data = load(HERE / "books.json.gz")
    state = site_books(1502, 3)
    training = site_books(1501, 0)
    for h in (*GATES, *CHAIN):
        assert state[h]["near"] == training[h]["near"]
    for gate, hold in SHUTTERS.items():
        assert set(state[gate]["near"]) & set(CHAIN) == {hold}
    predictions = forecasts()
    assert set(data) == {str(h) for h in SHUTTERS.values()}
    p = measurements()
    result, actuals = {}, {}
    for hold, (dose, pred) in predictions.items():
        assert set(data[str(hold)]) == set(map(str, GATES))
        rows = []
        actuals[hold] = {}
        for caller in GATES:
            counts, first_stop, span = read_window(
                state, data[str(hold)][str(caller)], caller, hold, dose
            )
            assert counts == Counter(pred[caller])
            actuals[hold][caller] = {k: Fraction(counts[k], dose) for k in GATES}
            rows.append(
                dict(
                    caller=caller,
                    terminalCounts=[counts[k] for k in GATES],
                    stops=counts[hold],
                    shutterCredits=span,
                    firstStop=first_stop,
                )
            )
        result[str(hold)] = dict(dose=dose, rows=rows)
    # Discard the shutter's own identity and all its readings. The changed
    # counts at the seven outside observers still identify which hold was made.
    assert (
        len(
            {
                tuple(q for i in GATES for q in rows[i].values())
                for rows in actuals.values()
            }
        )
        == 5
    )
    assert all(rows != p for rows in actuals.values())
    return dict(
        openTraining=[1501, 0], heldSource=[1502, 3], gates=GATES, shutters=result
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(verify(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "35 shutter trains: every rational endpoint forecast and all local shutter credits matched."
    )
