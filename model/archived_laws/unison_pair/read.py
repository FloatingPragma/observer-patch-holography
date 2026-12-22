"""Read the counters on a single delivery, without packet labels or the scheduler."""

import numpy as np
from .experiment import (
    ARMS,
    WIDTH,
    RANGES,
    OFFSET,
    NCOL,
    FIRE,
    UNUSED,
    REFUND,
    START,
    STEP,
    TURN,
    HIT,
    ORIENT,
    EXCHANGE,
    END,
    PLUS,
    MINUS,
    ARRIVAL,
    LEFTOVER,
)
from .tickets import require


def when(watch, marker):
    spots = np.argwhere(marker)
    require(spots.shape == (1, 2), "missing or ambiguous mark")
    t, i = spots[0]
    return int(i), int(watch[t, i])


def radar(lab):
    watch = lab[:, :, 0]
    rows = {}
    for i, (_, _, n) in enumerate(RANGES):
        signals = lab[:, :, OFFSET + 4 * i : OFFSET + 4 * i + 4]
        if n == 3:
            require(not signals.any(), "false reply")
            continue
        a, depart = when(watch, signals[:, :, 0])
        if not signals[:, :, 3].any():
            require(n == 2, "missing calibration")
            continue
        b, arrival = when(watch, signals[:, :, 1])
        c, sent = when(watch, signals[:, :, 2])
        h, end = when(watch, signals[:, :, 3])
        require(a != b and a == h and b == c and end > depart and sent >= arrival, "reply")
        rows.setdefault((a, b), []).append([depart, arrival, sent, end])
    require(len(rows) == 4, "directions")
    result = []
    for (a, b), data in rows.items():
        width = data[0][-1] - data[0][0]
        require(width > 0 and data[0][1] == data[0][2], "zero wait")
        x0, y0 = data[0][:2]
        dx, dy = data[1][0] - x0, data[1][1] - y0
        require(dx > 0 and dy > 0, "calibration")
        for u, v, w, r in data:
            require((v - y0) * dx == (u - x0) * dy, "held-out rate")
            require((r - u - width) * dy == (w - v) * dx, "corrected delay")
        rev = rows[b, a][0]
        require(width * dy == (rev[-1] - rev[0]) * dx, "return calibration")
        result.append(dict(source=a, mirror=b, twice_range=width, rate=[dx, dy], events=data))
    return result


def analyze(lab):
    require(lab.ndim == 3 and lab.shape[-1] == NCOL, "reader")
    measured = radar(lab)
    watch = lab[:, :, 0]
    results = {}
    for i, name in enumerate(ARMS):
        m = lab[:, :, 1 + i * WIDTH : 1 + (i + 1) * WIDTH]
        if name == "empty":
            require(not m.any(), "unexpected body")
            continue
        count = lambda k: int(m[:, :, k].sum())
        a, start = when(watch, m[:, :, START])
        f = count(FIRE) - count(UNUSED)
        require(count(ARRIVAL) == count(FIRE), "lost pump")
        b = count(REFUND)
        if name == "rest":
            mass = count(PLUS) + count(MINUS)
        E = mass + f - b
        P = f + b
        if name == "mixed":
            # The mixed sample is a distinct preparation with no incident beam.
            E, P = results["one"]["reading"][:2]
        # Forecasts use the pump, initial calibration and the earlier echo.
        predicted = ((E - P) // 2, (E + P) // 2)
        require(E >= P and (E - P) % 2 == 0, "energy")
        if P:
            # Identify the actual reflector by its emitted reading, without using the clock outcome.
            mirror = when(watch, m[:, :, HIT])[0]
            bearing = next(r for r in measured if r["source"] == a and r["mirror"] == mirror)
            distance = bearing["twice_range"]
            D, rem = divmod(distance * E, P)
            require(rem == 0, "waiting time")
            expected, rem = divmod(D * mass, E)
            require(rem == 0, "clock")
        else:
            distance = 0
            D = expected = mass
        require(predicted == (count(PLUS), count(MINUS)), "release beams")
        require(P == count(EXCHANGE), "reflection")
        if P:
            require(int(m[:, mirror, LEFTOVER].sum()) + P == 16, "independent withdrawal")
        home, end = when(watch, m[:, :, END])
        elapsed = end - start
        ticks = count(TURN)
        require(a == home and D == elapsed, "return duration")
        require((name in ("mixed", "tally")) == (ticks != expected), "wrong control")
        require(count(STEP) == D and count(ORIENT) == 0, "trip")
        if name == "mixed":
            require(ticks < expected, "mixed")
        if name == "tally":
            require(ticks > expected, "extra ticks")
        t, h = np.nonzero(m[:, :, STEP])
        require(len(t) == D and len(set(t.tolist())) == D, "history")
        x = np.cumsum(m[t, h, ORIENT])
        k = np.cumsum(m[t, h, TURN])
        r = np.arange(1, len(x) + 1)
        slack = r * r - x * x - k * k
        require(2 * max(x) == distance, "range comparison")
        if P and name not in ("mixed", "tally"):
            require(elapsed**2 == distance**2 + ticks**2, "interval")
            require(P * ticks == mass * distance, "recoil")
        results[name] = dict(
            source=a,
            input=[f, b],
            reading=[E, P],
            pulses=list(predicted),
            forecast=[D, expected],
            clock=[elapsed, ticks],
            round_trip=distance,
            within_cycle_violations=int(np.count_nonzero(slack < 0)),
            min_slack=int(min(slack)),
            first_eight=list(zip(x[:8].tolist(), k[:8].tolist())),
        )
    return dict(radar=measured, material=results)
