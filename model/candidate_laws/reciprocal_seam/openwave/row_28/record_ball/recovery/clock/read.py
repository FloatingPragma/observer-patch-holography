"""Exact phase residuals for the third-reference comparison on the recorded cell."""

from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from math import isqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ...beat import measure
from .. import read as recovery

HERE = Path(__file__).resolve().parent
D = 10**15
# Each gap has form (a + b sqrt(5))/2. The numerical denominator is 2D.
ROOT = isqrt(5 * D**2)
assert ROOT**2 < 5 * D**2 < (ROOT + 1) ** 2


def levels():
    eye = np.eye(12, dtype=np.int64)
    lap = 5 * eye
    for i, j in CELL_SEAMS:
        lap[i, j] = lap[j, i] = -1
    assert not np.any(lap.sum(axis=1))
    assert not np.any(lap @ (lap - 6 * eye) @ (lap @ lap - 10 * lap + 20 * eye))
    return [(0, 0), (5, -1), (6, 0), (5, 1)]


def gaps():
    return sorted(set((x - a, y - b) for (x, y), (a, b) in product(levels(), repeat=2)))


def defect(n, d, k, e):
    """Lower bound on distance to 12Z for n times (k*d - e)."""
    a, b = (n * (k * x - y) for x, y in zip(d, e))
    z = (a * D + b * ROOT) % (24 * D)
    return max(0, min(z, 24 * D - z) - abs(b))


def scan(n, modes):
    """Separate spectral choices are allowed even if they share no eigenstate."""
    return min(
        max(min(defect(n, d, k, e) for e in modes) for k in (2, 3))
        for d in modes
        if defect(n, d, 1, (0, 0)) > 0
    )


def report(entry, u, vector):
    assert entry["u"] == recovery.rnd(u)
    assert entry["v"] == [recovery.rnd(z) for z in vector]
    return {"u": str(u), "v": list(map(str, vector))}


def records(src):
    # Entries p and q are twice the report eigenvalues. No division by u.
    first, second = src["tests"]
    out = {}
    for name, entry, p, q in (
        ("first_half", first["stationary_half"], Q(1, 2), Q(1, 8)),
        ("second_half", second["stationary_half"], Q(1, 2), Q(3, 8)),
        ("expansion", src["expansion"]["setup"][0], Q(7, 8), Q(5, 8)),
    ):
        r = (p - q) / 2
        v = [r, 0, 0] if name == "expansion" else [0, 0, -r]
        out[name] = dict(**report(entry["end"], (p + q) / 2, v), p=str(p), q=str(q))
    out["transverse"] = dict(
        **report(first["transverse"]["end"], Q(1, 8), [Q(1, 24), Q(1, 24), 0]),
        p="(3+sqrt(2))/24",
        q="(3-sqrt(2))/24",
    )
    return out


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read():
    parent = HERE.parent / "record.json"
    src = json.loads(parent.read_bytes())
    assert src == json.loads(json.dumps(recovery.record()))
    hands = measure.HERE / "record.json"
    assert measure.record() == json.loads(hands.read_bytes())
    archive = json.loads(measure.ARCHIVE.read_bytes())
    assert src["manifests"] == archive["manifests"]
    (b,) = [x for x in archive["selected"] if x["exposure"]]
    assert b["id"] == src["sites"][2] and b["exposure"] == [97, 181]
    assert b["contact"] not in src["sites"]
    modes = gaps()
    assert len(modes) == 13
    # Each tested count is odd. Nonzero rational gaps are ±3, hence
    # no nonzero gap can alias to zero, even before taking the enclosure.
    bounds = {}
    for n, threshold in zip([1, *b["exposure"]], [23606, 10140, 13584], strict=True):
        assert all(defect(n, d, 1, (0, 0)) > 0 or d == (0, 0) for d in modes)
        w = scan(n, modes)
        assert Q(threshold, 10**5) < Q(w, 2 * D) < Q(threshold + 1, 10**5)
        bounds[str(n)] = dict(
            residual_lower_pi_over_six=threshold / 10**5,
            phase_chord_lower=(threshold // 3) / 10**5,
        )
        # On matched independent copies the same hand can supply its harmonics.
        assert scan(n, modes + [(10, -2), (15, -3)]) == 0
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        recovery_sha256=digest(parent),
        beat_sha256=digest(hands),
        archive_sha256=digest(measure.ARCHIVE),
        observer_0=src["sites"][1],
        archived=dict(
            owner=b["id"],
            contact=b["contact"],
            exposure=b["exposure"],
            clicks=b["clicks"],
        ),
        simulated=records(src),
        energy_levels_a_b=list(map(list, levels())),
        signed_gaps_including_zero=len(modes),
        lower_bounds=bounds,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable audit assertions")
    print(json.dumps(read(), indent=2))
