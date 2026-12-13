"""Two endpoint pulses measure the entropy response of overlapping colour pairs."""

from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np

from . import area_action as a
from ...research.free_records.box import cli
from ...runner import check

MIXED = np.eye(3) / 3
STEP = 1 / 52


def settings():
    """Four bases. Choose a projector uniformly over their twelve rays."""
    yield from (a.project(x) for x in np.eye(3))
    k = np.arange(3)
    for i in range(3):
        for j in range(3):
            yield a.project(np.exp(2j * np.pi * (i * k**2 + j * k) / 3)) / 3


def prepare():
    allowed = a.triple()
    ref = allowed / 26
    odd = [a.lift(a.ODD, j) for j in (0, 1)]
    x, y = [allowed @ op @ allowed - 8 * ref for op in odd]
    shifts = [(12 * x + y) / 66, (12 * y + x) / 66]
    response = [[a.mean(d, op) for op in odd] for d in shifts]
    np.testing.assert_allclose(response, np.eye(2), atol=1e-14, rtol=0)
    return ref, shifts


def endpoint(probe, pair, j):
    # j = 0 leaves A intact. Replace 0, then read 12. j = 1 reverses this.
    return np.kron(probe, pair) if j == 0 else np.kron(pair, probe)


def sequence(visits, j):
    u, v = visits
    return [u, v, u] if j == 0 else [u, v]


def detect(pair, j, visits):
    """Terminal probabilities on fresh copies. No observation during a flight."""
    steps = sequence(visits, j)
    rows = np.zeros((len(steps) + 1, 2))
    for p in settings():
        receiver = endpoint(p, a.PAIR, 1 - j)
        for arm, tag in enumerate((MIXED, p)):
            trial = endpoint(tag, pair, j)
            for n, u in enumerate([a.IDENTITY, *steps]):
                trial = u @ trial @ u.conj().T
                rows[n, arm] += a.mean(trial, receiver) / 12
    return rows


def entropy(p):
    return -(1 - p) * log((1 - p) / 6) - p * log(p / 3)


def experiment(r, visits, uniform=True):
    assert np.linalg.eigvalsh(r)[0] >= -1e-14
    records = []
    for j in (0, 1):
        pair = a.pair(r, j)
        odd = a.mean(pair, a.ODD)
        raw = detect(pair, j, visits)
        contrast = 1.5 * (raw[:, 1] - raw[:, 0])
        np.testing.assert_allclose(contrast[:-1], 0, atol=1e-14, rtol=0)
        inferred = float((8 * contrast[-1] - 1) / 3)
        assert abs(inferred - odd) < 1e-13
        if uniform:
            np.testing.assert_allclose(
                pair, (1 - odd) * a.EVEN / 6 + odd * a.ODD / 3, atol=1e-14, rtol=0
            )
        records.append(
            dict(
                pair=["A", "B"][j],
                sender=[0, 12][j],
                receiver=[12, 0][j],
                reference_and_tag=raw.tolist(),
                first_count=len(contrast) - 1,
                contrast=float(contrast[-1]),
                odd_from_pulse=inferred,
                entropy_from_pulse=entropy(inferred) if uniform else None,
            )
        )
    return records


def read(mounted=False):
    source = Path(a.__file__).with_suffix(".json").read_bytes()
    parent = json.loads(source)
    check(a.read(mounted), parent)
    visits = a.layer_matrices()
    ref, shifts = prepare()
    rows = {}
    for label, r in (
        ("reference", ref),
        ("A_plus", ref + STEP * shifts[0]),
        ("A_minus", ref - STEP * shifts[0]),
        ("B_plus", ref + STEP * shifts[1]),
        ("B_minus", ref - STEP * shifts[1]),
        ("full_mixture", a.IDENTITY / 27),
    ):
        rows[label] = experiment(r, visits)
    # The earlier order-sensitive transfer is not uniform within sign channels.
    rows["order_transfer"] = experiment(ref + STEP * a.variation(), visits, False)
    np.testing.assert_allclose(
        [row["contrast"] for row in rows["order_transfer"]],
        [row["contrast"] for row in rows["B_plus"]],
        rtol=0,
        atol=1e-14,
    )
    plus = rows["A_plus"][0]
    base = rows["reference"][0]
    return dict(
        release=parent["release"],
        seed=parent["seed"],
        manifest_sha256=parent["manifest_sha256"],
        area_action_sha256=sha256(source).hexdigest(),
        holders=parent["order"],
        step=STEP,
        entropy_per_contrast=8 * log(9 / 8) / 3,
        entropy_gain=plus["entropy_from_pulse"] - base["entropy_from_pulse"],
        trials=rows,
        proper_volume=None,
        proper_area=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
