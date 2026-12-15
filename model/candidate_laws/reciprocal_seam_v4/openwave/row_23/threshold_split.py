"""Compare two charge transitions while cancelling a common held flight."""

from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.electric import swap_term
from ...dynamics import PHASE_DENOMINATOR, RATE

GAP = Path(__file__).resolve().parents[1] / "row_02/charged_pair/gap.json"
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
N = 32768
WORDS = sorted(set(permutations((5, 5, 0, 0))), reverse=True)
EYE = np.eye(6)


def operators(f):
    # Locations 6 through 9. All other stocks and links stay in place.
    base = np.array([f, -3 - f] * 8)[:-1]
    fields = []
    for w in WORDS:
        a = (5,) * 6 + w + (0,) * 6
        delta = 3 * (np.minimum(np.arange(1, 16), 8) - np.cumsum(np.array(a) == 5)[:-1])
        fields.append(base + delta)
    swaps = []
    for i in range(3):
        columns = []
        for w, field in zip(WORDS, fields, strict=True):
            s = swap_term(w[i], w[i + 1], int(field[6 + i]))
            j = WORDS.index(w[:i] + (s.left, s.right) + w[i + 2 :])
            altered = field.copy()
            altered[6 + i] = s.flux
            np.testing.assert_array_equal(altered, fields[j])
            columns.append(j)
        swaps.append(EYE[columns])
    left, join, right = swaps
    cost = np.sum(np.square(fields), axis=1) / PHASE_DENOMINATOR
    h = np.diag(cost - cost[0]) + RATE * (2 * EYE - left - right)
    return h, join, left @ right


def returns(f, double, *, align=True):
    h, join, turn = operators(f)
    undo = turn if double and align else EYE
    start = EYE[-1 if double else 0]
    initial = (start[:, None] + (join @ start)[:, None] * np.array([1, -1])) / 2
    e, v = np.linalg.eigh(h)
    age = np.arange(N + 1)
    # Columns carry both initial signs and include their probabilities.
    phase = np.exp(-1j * np.outer(age, e))
    histories = (phase[:, None, :] * (v.T @ undo @ initial).T) @ v.T @ undo
    a, b = histories @ start, histories @ (join @ start)
    # Signed sum of the final sign tests with pulses 1 and -i.
    return 2 * (a.conj() * b) @ np.array([1, -1])


def pack(a):
    return np.rint(UNIT * a).astype(np.int64).tolist()


def low_line(z):
    # Average over the sum of 14 uniform delays, 0..3, at two adjacent stops.
    v = z[:44]
    for _ in range(14):
        v = np.convolve(v, np.ones(4) / 4, mode="valid")
    return pack((1 + np.column_stack((v.real, v.imag))) / 2)


def paired(p, d, bins):
    # Different copies for each factor, common delay for the two-copy product.
    both = np.column_stack((d[1:] * p[:-1], d[:-1] * p[1:]))
    data = []
    for k in bins:
        phase = np.exp((2j * np.pi * k / N) * np.arange(N))
        schedules = 1 + np.array([phase.real, -phase.real, phase.imag, -phase.imag])
        v = schedules @ both / N
        data.append(pack(0.5 + np.stack((v.real, v.imag), axis=-1) / 4))
    return data


def report():
    source = json.loads(GAP.read_bytes())
    rows = []
    for r in source["panels"]:
        f = r["field"]
        delta = np.mean(r["reading"]["clock_gap"])
        centre = round(N * (2 * delta + 18 * 0.0092592595) / (2 * np.pi))
        bins = [centre - 1, centre, centre + 1]
        p, d = returns(f, False), returns(f, True)
        hidden = d * np.cos(2 * np.pi * np.arange(N + 1) / N)
        rows.append(
            dict(
                f=f,
                bins=bins,
                lines=[low_line(p), low_line(d)],
                native=paired(p, d, bins),
                unaligned=paired(p, returns(f, True, align=False), bins),
                hidden=paired(p, hidden, bins),
            )
        )
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        prior_sha256=sha256(GAP.read_bytes()).hexdigest(),
        holders=source["holders"][6:10],
        scale=UNIT,
        counts=N,
        trials=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
