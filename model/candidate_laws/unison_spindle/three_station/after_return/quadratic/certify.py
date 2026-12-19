"""Exact comparisons of the stored pilot meter differences after reunion."""

import json
from pathlib import Path
import sys

import numpy as np

from .. import listen

HERE = Path(__file__).parent
SCALE = 1 << 110
DEN = (5 * SCALE) ** 2
LABELS = (201, *range(280, 316))
# Multiplier and positive test vector for strict diagonal dominance.
TESTS = {"ring": (40, (1,) * 5), "edge": (60, (3, 2, 2, 2, 2))}


def dyadic(x):
    numerator, denominator = x.as_integer_ratio()
    if SCALE % denominator:
        raise ValueError("increase exact scale")
    return numerator * (SCALE // denominator)


def difference(x, y):
    exact = np.frompyfunc(dyadic, 1, 1)
    return exact(x) - exact(y)


def matrices(a, b, incidence):
    edge, corner = np.nonzero(incidence)
    count = np.bincount(corner)
    if not np.isin(count, (5, 6)).all():
        raise ValueError("unexpected ring degree")
    sign = incidence[edge, corner].astype(int)
    weight = (30 // count)[corner, None]
    out = {frame: [] for frame in TESTS}
    for label in LABELS:
        # The next opening loop precedes its kick, so it sees this same close.
        electric = difference(a["close"][label - 1], b["close"][label - 1])
        trace = difference(a["rate"][label], b["rate"][label])
        x = np.column_stack((electric[edge] * 5, trace[corner] * weight))
        if x.shape != (3840, 5) or np.max(abs(x)) >= 25 * SCALE:
            raise ValueError("outside the rounding estimate")
        for frame, columns in (("ring", [0]), ("edge", [2, 4])):
            y = x.copy()
            y[:, columns] *= sign[:, None]
            out[frame].append((y.T @ y).tolist())
    return out


def margin(grams, frame):
    factor, vector = TESTS[frame]
    g = np.asarray(grams, dtype=object)
    if g.shape != (len(LABELS), 5, 5) or not np.array_equal(g, g.swapaxes(1, 2)):
        raise ValueError("expected symmetric five-channel comparisons")
    if not g[0].any():
        raise ValueError("vanishing baseline")
    d = g[1:] - factor * g[0]
    residual = (2 * np.eye(5, dtype=int) * d - abs(d)) @ vector
    if residual.min() <= 0:
        raise ValueError("dominance failed")
    return residual.min() / DEN


def run(pilot):
    path = listen.HERE.parent / "settlements" / "manifest.json"
    manifest = json.loads(path.read_bytes())
    info, tapes, receipts = {}, {}, {}
    for k in ("000", "100", "110"):
        info[k], tapes[k], receipts[k] = listen.receive(pilot, k, manifest["arms"][k])
    for meter in ("close", "rate"):
        np.testing.assert_array_equal(tapes["100"][meter], tapes["110"][meter])
    delta = listen.current(info["000"]) - listen.current(info["100"])
    if not np.array_equal(np.flatnonzero(delta.any(1)) + 1, [199, 200, 201]):
        raise ValueError("changed later drive or preparation")
    d, _ = listen.balance.design(info["000"])
    c = listen.balance.loops(info["000"], d)
    np.testing.assert_array_equal(delta.sum(0), -c[:, 136] + c[:, 297] - c[:, 444])
    grams = matrices(tapes["000"], tapes["100"], c)
    for frame in TESTS:
        print(frame, margin(grams[frame], frame))
    return dict(
        manifest=listen.booking.digest(path),
        receipts=receipts,
        labels=list(LABELS),
        denominator=DEN,
        matrices=grams,
    )


if __name__ == "__main__":
    data = run(Path(sys.argv[1]))
    (HERE / "matrices.json").write_text(json.dumps(data, indent=1) + "\n")
