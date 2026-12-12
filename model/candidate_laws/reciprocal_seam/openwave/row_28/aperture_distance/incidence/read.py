"""Four first replies and a held incidence under the common-event hypothesis."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from .. import flashes as f

HERE = Path(__file__).resolve().parent
WATCH = (2, 18, 10, 15)
WORDS = list(product((-1, 0, 1), repeat=4))


def first(trace):
    return next(i for i, row in enumerate(trace) if any(row))


def predict(trigger, q, r, mark_at_18, order_at_10, three_at_15):
    """Only the three witness arrivals enter from loop 15."""
    if any(len(t) != 4 for t in (trigger, q, r, order_at_10)) or len(three_at_15) != 3:
        raise ValueError("Withhold the fourth incidence")
    if any(len(set(t)) != 1 for t in (trigger, q, r, three_at_15)):
        raise ValueError("Missing coincidence")
    if len(set(order_at_10)) != 4 or mark_at_18 <= r[0]:
        raise ValueError("Missing distinctness witness")
    return three_at_15[0]


def delta(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def norm(x):
    return max(map(abs, x))


def decode(pair, early, tail, late, epsilon=f.ERROR):
    a, b = pair
    (x,) = [k for k in (-1, 0, 1) if norm(delta(a, [k * z for z in early])) <= epsilon]
    rem = delta(b, [x * z for z in tail])
    (y,) = [
        v
        for v in product((-1, 0, 1), repeat=3)
        if norm(delta(rem, f.code(late, v))) <= (1 + abs(x)) * epsilon
    ]
    return (x, *y)


def recover(rows):
    early = rows[0][:6]
    tail = rows[0][6:]
    assert all(not any(row[:6]) for row in rows[1:])
    late = [row[6:] for row in rows[1:]]
    residual_gap = min(
        norm(f.code(late, v)) for v in product(range(-2, 3), repeat=3) if any(v)
    )
    gap = min(norm(f.code(rows, v)) for v in product(range(-2, 3), repeat=4) if any(v))
    assert gap == residual_gap < norm(early) and gap > 4 * f.ERROR
    for w in WORDS:
        raw = f.code(rows, w)
        assert decode((raw[:6], raw[6:]), early, tail, late) == w
    return dict(
        early=early,
        tail=tail,
        late=late,
        raw_minimum_gap=gap,
        residual_minimum_gap=residual_gap,
        per_arm_error=f.ERROR / 2,
        per_difference_error=f.ERROR,
        after_tail_error=2 * f.ERROR,
        remaining_half_gap=gap / 2 - 2 * f.ERROR,
        decoded=len(WORDS),
    )


def record(mounted=None):
    src, cols, n, depth, *_ = f.pilot.geometry(mounted)
    rims = {i: f.sky.rim(cols[i], n[i]) for i in (*f.SEND, *WATCH)}
    assert all(len(r) == 6 for r in rims.values())
    assert len({u for row in rims.values() for edge in row for u in edge}) == 48
    assert f.pilot.HOME in {u for e in rims[2] for u in e}
    assert max(depth) == 12 and depth[2] == 0 and max(depth[i] for i in f.SEND) == 5
    sides = f.pilot.signs(cols)

    def panel(x, i):
        return tuple(-cols[i][e] * x.get(e, F(0)) for e in rims[i])

    def covered(x):
        assert all(len(sides[e]) == 2 for e, v in x.items() if v)

    def path(x, last):
        seq = [x, *f.pilot.direct(cols, n, x, last)]
        for z in seq[:-1]:
            covered(z)
        return {i: [panel(z, i) for z in seq] for i in rims}

    out = path(cols[2], 4)
    trigger = [first(out[i]) for i in f.SEND]
    assert trigger == [4] * 4
    raw = [path(cols[i], 6) for i in f.SEND]
    arrivals = {i: [first(row[i]) for row in raw] for i in WATCH}
    q, r, order, at15 = (arrivals[i] for i in WATCH)
    assert q == r == [4] * 4 and order == [3, 4, 5, 6]
    assert all(
        sum(out[j][4]) == sum(row[2][4]) > 0 for j, row in zip(f.SEND, raw, strict=True)
    )
    mark = q[0] + first(out[18])
    assert mark == 5 and not any(out[18][0])
    forecast = predict(trigger, q, r, mark, order, at15[1:])
    assert forecast == 5 and at15[0] == 2
    firsts = {
        i: [row[i][s] for row, s in zip(raw, arrivals[i], strict=True)] for i in WATCH
    }
    assert min(norm(z) for series in firsts.values() for z in series) > 2 * f.ERROR
    assert (
        min(norm(out[i][4]) for i in f.SEND) > 2 * f.ERROR
        and norm(out[18][1]) > 2 * f.ERROR
    )
    gaps = {i: F(f.receiver(firsts[i])["minimum_separation"]) for i in f.LISTEN}
    rows = [row[15][2] + row[15][5] for row in raw]
    result = recover(rows)

    def launch(word):
        return {
            e: sign * w
            for j, sign in zip(f.SEND, word, strict=True)
            for e, w in cols[j].items()
            if sign
        }

    # Independent replay with the trigger left running. Read, then inject.
    # Parking has the same P and scheduled Q, no relay writes.
    def arm(word, mark_on=True):
        x, b = {}, {}
        log = []
        for t in range(11):
            log.append({i: panel(x, i) for i in rims})
            if t == 10:
                break
            impulse = (
                cols[2]
                if t == 0 or (t == 8 and mark_on)
                else launch(word)
                if t == 4
                else {}
            )
            for e, v in impulse.items():
                x[e] = x.get(e, 0) + v
            covered(x)
            for j, col in enumerate(cols):
                curl = sum(w * x.get(e, 0) for e, w in col.items())
                if curl:
                    b[j] = b.get(j, 0) - F(2, n[j]) * curl
            for j, val in b.items():
                for e, w in cols[j].items():
                    x[e] = x.get(e, 0) + w * val / 3
        return log

    blank = (0, 0, 0, 0)
    parked = arm(blank)
    unmarked = arm(blank, False)
    check = [delta(parked[t][18], unmarked[t][18]) for t in (8, 9)]
    assert check == out[18][:2]
    trials = []
    for word in [(1, -1, 1, -1), (-1, 1, -1, 1)]:
        direct = path(launch(word), 6)
        obs = arm(word)
        assert all(obs[4][j] == out[j][4] for j in f.SEND)
        for i in WATCH:
            for t in range(7):
                assert (
                    delta(obs[4 + t][i], parked[4 + t][i])
                    == direct[i][t]
                    == f.code([row[i][t] for row in raw], word)
                )
        pair = [direct[15][t] for t in (2, 5)]
        decoded = decode(pair, result["early"], result["tail"], result["late"])
        assert decoded == word
        trials.append(
            dict(
                sent=word,
                observed_at_15=[obs[t][15] for t in (6, 9)],
                difference=pair,
                decoded=decoded,
            )
        )
    result = dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports_sha256=src["ports_sha256"],
        home=f.pilot.HOME,
        rims=rims,
        sources=f.SEND,
        survey_depth=max(depth),
        max_relay_depth=5,
        trigger=trigger,
        trigger_reports=[out[i][4] for i in f.SEND],
        arrival_offsets=arrivals,
        first_reports=firsts,
        common_report_gaps=gaps,
        mark_offset_at_18=mark,
        mark_reports=check,
        predicted_116_at_15=forecast,
        observed_116_at_15=at15[0],
        two_reports=result,
        parking_at_15=[parked[t][15] for t in (6, 9)],
        trials=trials,
    )
    return json.loads(json.dumps(result, default=str))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), indent=2))
