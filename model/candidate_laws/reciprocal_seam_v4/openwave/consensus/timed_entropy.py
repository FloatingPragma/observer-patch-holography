"""Compare complete, time-labelled regional records on the two fixed contacts."""

from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli
from ...source import check_chart
from . import area_action as a
from . import duration_source as d
from . import volume_response as v

LINEAR = np.array([4, 3, 3, 4]) / 14
QUADRATIC = np.array([64, 108, 97, 108, 64]) / 441
P0 = 4 / 13
SLOPE = log(9 / 8)


def compare(r, visits):
    f, q, x, y = d.setup(visits)
    target = a.mean(r, q)
    signals = []
    pulses = []
    for _ in range(5):
        pair = v.experiment(r, visits)
        last = [m["reference_and_tag"][-1] for m in pair]
        pulses.append(last)
        # Independent control/tag comparisons at 12 and 0.
        signals.append([4 * (b - a0) - 1 / 3 for a0, b in last])
        r = f @ r @ f.conj().T
    signals = np.array(signals)
    assert 0.01 < signals.min() and signals.max() < 0.95
    rows = {}
    for name, w in (("linear", LINEAR), ("quadratic", QUADRATIC)):
        values = signals[: len(w)]
        avg = w @ values
        np.testing.assert_allclose(avg, target, rtol=0, atol=2e-13)
        # Entropy conditioned on recorded stop. Equal channel probabilities
        # inside each sign follow from the common colour rotation symmetry.
        visible = w @ np.vectorize(v.entropy)(values)
        hidden = [float(v.entropy(x)) for x in avg]
        rows[name] = dict(
            odd=avg.tolist(),
            tagged=visible.tolist(),
            pooled=hidden,
            clock_information=(hidden - visible).tolist(),
            fixed_pair_difference=float(visible[0] - visible[1]),
        )
    return dict(
        endpoint_control_tag=pulses,
        probabilities=signals.tolist(),
        conserved_odd=target,
        summaries=rows,
    )


def read(mounted=False):
    info = check_chart(mounted)
    raw = Path(d.__file__).with_suffix(".json").read_bytes()
    source = json.loads(raw)
    assert info["manifest_sha256"] == source["manifest_sha256"]
    visits = a.layer_matrices()
    f, q, x, y = d.setup(visits)
    ref = a.triple() / 26
    z = (x - q) / d.NORM
    mixed = d.branches(f)
    sym, low, _ = mixed
    records = {}
    for key, w in (("oscillating", z), ("stationary", low - sym)):
        for name, t in (("minus", -v.STEP), ("plus", v.STEP)):
            rho = ref + t * w
            assert np.linalg.eigvalsh(rho)[0] > -1e-14
            records[key + "_" + name] = compare(rho, visits)
    for t in (x, y):
        expr = np.zeros_like(t, dtype=complex)
        for weight in QUADRATIC:
            expr += weight * t
            t = f.conj().T @ t @ f
        np.testing.assert_allclose(expr, q, rtol=0, atol=1e-13)
    moment = {}
    for key, w in (("linear", LINEAR), ("quadratic", QUADRATIC)):
        axes = np.array(
            [(2 * np.arange(len(w)) - j) * np.arccos(-0.75) for j in (0, 1)]
        )
        moment[key] = (np.cos(axes) ** 2 @ w).tolist()
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        holders=list(a.NAMES),
        step=v.STEP,
        alpha=SLOPE / (2 * source["g"]),
        linear=LINEAR.tolist(),
        quadratic=QUADRATIC.tolist(),
        stationary_entropy_slope=SLOPE * a.mean(low - sym, x),
        cosine_second_moment=moment,
        trials=records,
        proper_volume=None,
        area=None,
        spacetime_stress=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
