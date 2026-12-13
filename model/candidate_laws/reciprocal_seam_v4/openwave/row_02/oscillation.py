"""An electric return clock that survives opening the middle contact."""

from math import acos, asin, cos, hypot, sin, sqrt

import numpy as np

from ...dynamics import Sector
from ...research.free_records.box import cli
from .apparatus import PATHS, book, wiring
from .pair import ERROR, SEED, TRIALS, mean, phase, sample, simulate

PATH = PATHS[0][0]
STOPS = (1, 2, 3, 5, 11, 37, 89)
UPPER = 4


def neutral(s):
    labels = {a: UPPER if a in (PATH[0], PATH[-1]) else 0 for a in PATH}
    return Sector(s.edges, labels, (0, 0, 0))


def alternatives(s, label):
    words = []
    for end in (PATH[:2], PATH[-2:]):
        w = tuple(label if i in end else 0 for i in s.owners)
        words.append(np.eye(len(s.words))[s.words.index(w)])
    return words


def report(s, initial, sweeps):
    """Compare the loads of the left pair. No projection during the release."""
    counts = np.zeros(3)
    for word, p in s.distribution(2 * sweeps, initial).items():
        left = sum(word[s.owners.index(a)] != 0 for a in PATH[:2])
        counts[left] += p
    return counts


def outcomes(s, label=5, control="odd"):
    left, right = alternatives(s, label)
    rows = []
    for n in STOPS:
        if control == "copy":
            row = (report(s, left, n) + report(s, right, n)) / 2
        elif control in ("even", "odd"):
            v = left + (1 if control == "even" else -1) * right
            row = report(s, v / sqrt(2), n)
        else:
            raise ValueError("Unknown preparation")
        rows.append(row)
    return rows


def fit(rows):
    """The first two losses alone fix the folded beat and its visibility."""
    p, q = (mean(rows[j], (0, 1, 0)) for j in (0, 1))
    if not 0 < p - ERROR or not 0 < q - ERROR or q + ERROR >= 4 * (p - ERROR):
        raise ValueError("Unresolved two-stop calibration")
    low = acos(sqrt((q + ERROR) / (4 * (p - ERROR))))
    high = acos(sqrt((q - ERROR) / (4 * (p + ERROR))))
    weak = (p - ERROR) / sin(high)**2
    strong = (p + ERROR) / sin(low)**2
    if strong >= 1:
        raise ValueError("No resolved survival floor")
    forecast = []
    for n in STOPS[2:]:
        # sin^2 is 1-Lipschitz. Include extrema inside the angular interval.
        r = n * (high - low) / 2
        z = sin(n * (high + low) / 2)**2
        forecast.append([weak * max(0, z - r), strong * min(1, z + r)])
    return dict(
        folded_radians_per_sweep=[2 * low, 2 * high],
        visibility=[weak, strong],
        charged_floor=1 - strong,
        predicted_split=forecast,
    )


def predict(first, second, quiet):
    """Independent calibration from the end-pair experiment and a neutral hop."""
    a, e = phase(first)
    b, f = phase(second)
    d, dd = (b-a)/2, (e+f)/2
    p = mean(quiet, (0, 1, 0))
    if not ERROR < p < 1 - ERROR:
        raise ValueError("Unresolved neutral calibration")
    low, high = (asin(sqrt(p + x)) for x in (-ERROR, ERROR))
    g = (low + high) / 2
    w = hypot(g, d)
    t = cos(w)*cos(d-g) - d/w*sin(w)*sin(d-g)
    # Each traceless generator changes in norm by at most dd + dg.
    err = 2 * (dd + (high - low)/2)
    if not 0 < t - err < t + err < 1:
        raise ValueError("Unresolved trace")
    return [2 * acos(t + err), 2 * acos(t - err)]


def read(mounted=False):
    info, links = wiring(mounted)
    source = book(links, PATHS[0], 0)
    rng = np.random.default_rng(SEED + 1)

    def collect(*args):
        return [sample(rng, row) for row in outcomes(*args)]

    phases = [
        [sample(rng, row) for row in simulate(book(links, route, 0), route[0], 0)]
        for route in PATHS[:2]
    ]
    quiet = collect(neutral(source), UPPER)
    predicted = predict(*phases, quiet[0])
    ports = [collect(book(links, PATHS[0], k)) for k in range(4)]
    return dict(
        source=info, path=list(PATH), sweeps=list(STOPS), seed=SEED+1,
        trials=TRIALS, error=ERROR, calibration=phases, neutral=quiet,
        predicted_beat=predicted, settings=ports, fit=fit(ports[0]),
        same_sign=collect(source, 5, "even"), copied=collect(source, 5, "copy"),
        asymmetric=collect(book(links, PATHS[0], 0, right=3)),
        electron_rest_energy=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
