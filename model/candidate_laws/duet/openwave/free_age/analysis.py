"""Work and phase readouts on the same unsteered free trials."""

import json
from math import exp, log
from pathlib import Path

from model.candidate_laws.duet.receipts import same

from . import carrier, frequency, meter

RECEIPT = Path(__file__).with_suffix(".json")


def poststop(follow):
    # The next questions at 1 after tags 1 and 2 see a sharp score.
    # Sum over all terminal work outcomes, with no filter on the next answer.
    rows = []
    for q in (7, 8, 9, 10):
        y, n = [sum(follow[1, t, q, b] for t in (1, 2)) for b in (1, 0)]
        rows.append([q / 2, y, n])

    def score(energy):
        total = 0
        for q, y, n in rows:
            p = exp(-carrier.BETA * (q - energy))
            total += y * log(p) + n * log(1 - p)
        return total

    def boundary(lo, hi):
        # Concavity and a positive likelihood at 1 select the component.
        if score(hi) >= score(1) - log(100):
            return hi
        for _ in range(50):
            t = (lo + hi) / 2
            if score(t) >= score(1) - log(100):
                lo = t
            else:
                hi = t
        return hi

    return dict(
        price_ready_wait=rows,
        log_gain_over_zero=score(1) - score(0),
        log_gain_over_double=score(1) - score(2),
        unit_interval=[boundary(1, -20), boundary(1, 3.49999)],
    )


def collect(data=None):
    if not __debug__:
        raise RuntimeError("Use assertions")
    records, totals, sharp, follow = carrier.observations() if data is None else data
    report, coeffs, away = meter.compare(records)
    # Count the certified upper-plane ready and wait answers per incoming price.
    sharp_rows = [
        [q / 2, sharp[q, 1], sharp[q, 0]] for q in sorted(set(x[0] for x in sharp))
    ]
    p, d = [sharp[q, 1] / (sharp[q, 1] + sharp[q, 0]) for q in (6, 7)]
    return dict(
        sha256=carrier.PIN,
        totals=dict(totals),
        upper_price_ready_wait=sharp_rows,
        upper_slope=2 * log(p / d),
        post=poststop(follow),
        comparisons=report,
        constant=frequency.invert(coeffs),
        away_only=frequency.invert(away),
    )


def verify(data=None):
    result = collect(data)
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    result = collect()
    if not RECEIPT.exists():
        RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    assert same(result, json.loads(RECEIPT.read_text()))
    print(json.dumps(result, indent=1))
