"""Work coefficients at the two exits from the third local record alone."""

import json
from math import sqrt
import numpy as np
from ....chime import memory
from ....unison_reply import front, packet
from . import exposures, fresh


def measure(peers, codes, lo, hi, close):
    """Arrays at the three contacts of 3. Offers and closes follow chart order."""

    def read(site):
        word = int(codes[list(peers).index(site)])
        return word // 3 % 3 - word // 27

    gains = [read(site) for site in (4, 8)]
    avg = (lo + hi) / 2
    rest = close - gains
    first = float((avg[0] - avg[1]) / 6)
    kinetic = float((rest[0] - rest[1]) / 6)
    return dict(
        first=first, kinetic=kinetic, midpoint=(first + kinetic) / 2, gains=gains
    )


def report():
    ref = next(arm for name, arm in fresh.load() if name == "11-0")
    info, tape, _ = ref
    rows = {}
    for name, (i, t, h) in exposures.load():
        if len(h) < 3:
            raise ValueError("missing measurement")
        for key in ("initial_loads", "faces", "partners", "neighbors", "ballots"):
            if i[key] != info[key]:
                raise ValueError("preparation")
        words = front._words(i)
        np.testing.assert_array_equal(words[:2], front._words(info)[:2])
        for k in t:
            np.testing.assert_array_equal(t[k][:2], tape[k][:2])
        cols = memory.chart(i)[2][3]
        if set(cols) != {2, 3, 27} or [
            tuple(p) for p in front.field.layout(i).pair[[3, 27]]
        ] != [(3, 4), (3, 8)]:
            raise ValueError("location")
        readings = [t[k][2, [3, 27]] for k in ("lo", "hi", "close")]
        row = measure(t["lab"][2, 3], words[2, 3], *readings)
        rows[name] = dict(writes=len(h), **row)
    if len(rows) != 64:
        raise ValueError("exposures")
    summary = {}
    for key, target in [
        ("first", 0.28900153),
        ("kinetic", 0.06895272),
        ("midpoint", 0.17897713),
    ]:
        values = [row[key] for row in rows.values()]
        mean = float(np.mean(values))
        se = 1 / sqrt(len(rows) * (12 if key == "midpoint" else 6))
        summary[key] = dict(
            prediction=target,
            mean=mean,
            standard_error=se,
            sample_error=float(np.std(values, ddof=1) / sqrt(len(values))),
            deviations=(mean - target) / se,
            interval=[mean - 3 * se, mean + 3 * se],
        )
    return dict(
        receipt=packet.digest(exposures.BOOK),
        reference=packet.digest(fresh.BOOK),
        summary=summary,
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
