"""An aperture response test from one side and the number of launches it costs."""

from math import sqrt
from pathlib import Path
import json
import numpy as np
from . import single_stop as s

OUT = Path(__file__).with_suffix(".json")
U, _, V = s.RIMS


def lower(n):
    # One centred nonzero tap of amplitude 1/sqrt(pi) has unit occupied norm.
    return n * (1 - sqrt(1 - U * U)) / (8 * U**3) - sqrt(1 - U * U) / (4 * U**3 * n)


def three_taps(n):
    q = sqrt(1 - U * U)
    return n * (1 - q) / (6 * U**3) - 8 * q / (15 * U**3 * n)


def forms(stop):
    n = s.d.N
    a = s.d.marks.ORIGIN + stop / n
    k, t, v = s.forms(s.d.SIZE)
    return -a * n * k + t, -n * (a * a + 1 / n**2 + 1 / 4) * k + 2 * a * t - v / n


def menus(size):
    """The count or one of ten disjoint pair settings."""
    ids = np.arange(size)
    yield ids, ids, 1
    for length in range(1, 5):
        for parity in (0, 1):
            x = ids[(ids + length < size) & ((ids // length) % 2 == parity)]
            for axis in {1: (1,), 2: (1, 1j), 3: (1,), 4: (1j,)}[length]:
                yield x, x + length, axis


def outcomes(a, b, menu):
    i, j, z = menu
    return 11 * np.array([(h[i, j] * np.conj(z)).real for h in (a, b)])


def safe_scale(a, b):
    """Sufficient with either sign, including all intermediate radii."""

    def w(r):
        return (a - sqrt(1 - r * r) * b) / (2 * r)

    qlo, qhi = sqrt(1 - V**2), sqrt(1 - U**2)
    slopes = np.maximum(abs(b / qlo - a), abs(b / qhi - a)) / (4 * U**3)
    return float(np.max([abs(w(U)) / U**2, abs(w(V)) / (1 - V**2), slopes]))


def sweep(stop):
    a, b = forms(stop)
    bound = max(safe_scale(*outcomes(a, b, menu)) for menu in menus(len(a)))
    return dict(stop=stop, sufficient_eta_times_copies=bound)


def pulse(n, width):
    idx, g = s.d.marks.shape(width, n)
    stop = np.arange(idx[0] - 1, idx[-1] + 2)
    c, mean = s.d.marks.launch(idx, g, stop, s.d.marks.blank())
    power = 2 * n * (2 * s.d.marks.probabilities(c, mean)["agree"] - 1) / c**2
    stamps = s.d.marks.ORIGIN + stop / n
    moments = np.array([power @ stamps**i for i in range(3)])
    norm = 1 / c - 1
    return dict(
        width=width,
        occupied_norm=norm,
        price=moments[0],
        required_eta_times_copies=s.required(moments, U) / (norm * U**2),
    )


def report():
    return dict(
        scope="One side of real signed preparation. Normalized proper area and the enclosing balance are hypotheses. Constructed scores model the response only.",
        centered=[
            dict(
                n=n,
                one_tap_floor=lower(n),
                three_tap_floor=three_taps(n),
                pulses=[pulse(n, w) for w in (1 / 80, 1 / 160, 1 / 320)],
            )
            for n in (960, 1920, 3840, 7680)
        ],
        controls=[sweep(t) for t in s.d.STOPS],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
