"""Independent electric-moment estimate on each complete ordinary history."""

import json
from math import sqrt, log

import numpy as np

from ..reader import arrangements
from . import settle
from .forecast import circuits

PRICE = 48 * log(2)


def records():
    meta = json.loads((settle.VIEW / "manifest.json").read_bytes())
    cases = meta.pop("cases")
    if meta != settle.pin() or cases.keys() != settle.BOOK.keys():
        raise ValueError("wrong archive")
    law = settle.s.law
    for key, seed in settle.BOOK.items():
        sample = law.simulate(2, seed, late=True)
        _, receipt = settle.packet(sample)
        case = cases[key].copy()
        case.pop("file")
        if case != receipt:
            raise ValueError("archive does not match replay")
        head, tape, _, _ = law.deliver(*sample, 0)
        yield key, head, tape


def meter(c, opening, final_close, loops):
    """No load word, gain, sign, pulse, order, or earlier close is an input."""
    weight = 6 / np.abs(c).sum(1)
    y = (2 * loops[..., 1] - 3 * loops[..., 3]) / 5
    return np.diff(opening, axis=0, append=final_close[None, :]) + (y * weight) @ c / 3


def coefficients(r, c):
    # Interior opening errors contribute to the preceding and current difference.
    o = -np.diff(r, axis=0, prepend=np.zeros_like(r[:1]))
    last = r[-1]
    loop = (r @ c.T) * (6 / np.abs(c).sum(1)) / 3
    return o, last, loop


def score(head, tape):
    mesh, _, _, a, b, x = arrangements(head, tape["lab"])
    _, c = circuits(mesh)
    predicted = (b - a) / 2
    r = (x - a) - predicted
    odd = (a + b) % 2
    np.testing.assert_array_equal(4 * r**2, odd)
    if not np.array_equal(np.sign(r) * odd, np.sign(tape["lo"] - tape["hi"]) * odd):
        raise ValueError("contact rule")
    read = meter(c, (tape["lo"] + tape["hi"]) / 2, tape["close"][-1], tape["rate"])
    estimate = metrics(r, odd, x, a, b, read, predicted, c)
    # First links are prepared from the same draws as first winners.
    # Only on later labels is the gradient known before both offers.
    later = metrics(r[1:], odd[1:], x[1:], a[1:], b[1:], read[1:], predicted[1:], c)
    return dict(**estimate, after_initialization=later)


def metrics(r, odd, x, a, b, read, predicted, c):
    o, last, loop = coefficients(r, c)
    variances = np.array([np.sum(o**2), np.sum(last**2), 13 * np.sum(loop**2) / 25]) * 3
    var = float(sum(variances))
    energy = float(np.sum(r**2))
    measured = float(np.sum(r * (read - predicted)))
    z = (measured - energy) / sqrt(var)
    ratios = {
        str(k): ((measured - k * energy) ** 2 - (measured - energy) ** 2) / (2 * var)
        for k in (0, -1)
    }
    return dict(
        writes=len(x),
        contacts=a.size,
        odd=int(odd.sum()),
        lower_wins=int((r > 0).sum()),
        cancellations=int((abs(b - a) == 2).sum()),
        expected_cost=energy / 12,
        measured_cost=measured / 12,
        meter_variances=variances.tolist(),
        surprisal_nats=float(odd.sum()) * log(2),
        measured_nats=PRICE * measured / 12,
        standard_error_nats=PRICE * sqrt(var) / 12,
        coefficient=measured / energy,
        standard_error=sqrt(var) / energy,
        z=z,
        log_ratios=ratios,
        pass_both=abs(z) < 4 and min(ratios.values()) > log(600),
    )


def report():
    return {key: score(head, tape) for key, head, tape in records()}


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
