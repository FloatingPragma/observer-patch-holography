"""Evaluate the actual entropies on held mixtures without a frozen decoder."""

import json
import numpy as np
from scipy.special import entr
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.budget import (
    read as b,
)


def test_record():
    assert b.run() == json.loads((b.HERE / "readings.json").read_bytes())


def entropies(prob, law):
    joint = prob[:, None] * law
    y = joint.sum(axis=0)
    return np.array([entr(y).sum(), (y * entr(joint / y)).sum()])


def test_saturation_and_derivative():
    # Change the active fraction too. Only the clock conversion needs dilution.
    for x in b.r.DIRECTIONS.values():
        shifts, p, d = b.reference(x)
        for blank in [b.folded(8), np.array([0.01, 0.2, 0.32, 0.47])]:
            law = np.array([np.roll(blank, k) for k in shifts])
            for eps in [float(b.r.EPS), 0.5]:
                q = p.copy()
                q[0] = 1 - eps
                q[1:] *= eps / float(b.r.EPS)
                v = entropies(q, law)
                assert abs(v.sum() - entr(q).sum() - entr(blank).sum()) < 1e-12
                for t in [-1 / 24, 1 / 24]:
                    a = q + eps * t * d
                    assert min(a) > 0
                    w = entropies(a, law)
                    loss = a @ np.log(a / q)
                    assert loss > 0
                    assert abs((v - w).sum() - loss) < 1e-12
                if eps == float(b.r.EPS) and len(blank) == b.COUNT:
                    t = 1 / 256
                    diff = (
                        entropies(q + eps * t * d, law)
                        - entropies(q - eps * t * d, law)
                    ) / (2 * t * eps)
                    assert abs(diff[0] - b.evaluate(8, x)["readout"]) < 1e-8
                    assert abs(diff[1] - b.evaluate(8, x)["decoder"]) < 1e-8


def test_resolution_control():
    # Drop the low bits of each code. The remaining bins need no longer
    # permute under a shift in the original code.
    steps, _, d = b.reference([-1, 0, 1])
    fine = np.array([np.roll(b.folded(8), k) for k in steps])
    coarse = fine.reshape(len(steps), 8, -1).sum(axis=2)
    assert abs(d @ entr(fine).sum(axis=1)) < 1e-12
    assert abs(d @ entr(coarse).sum(axis=1)) > 0.001


def test_one_outside_contact():
    from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.budget import (
        one,
    )

    receipt = one.run()
    assert receipt == json.loads((b.HERE / "one.json").read_bytes())
    mu = list(map(b.Q, receipt["shifts"]))
    assert receipt["control"]["actual"] == "-1/204"
    assert receipt["control"]["uncorrected"] == "-35/204"
    for name, x in b.r.DIRECTIONS.items():
        shifts, q, d = b.reference(x, mu)
        row = receipt["directions"][name]
        for variance in [6, 8, 10]:
            law = np.array([np.roll(b.folded(variance), k) for k in shifts])
            t = 1 / 64
            h = t * float(b.r.EPS)
            slope = (entropies(q + h * d, law) - entropies(q - h * d, law)) / (2 * h)
            assert abs(slope.sum()) < 1e-8
            expected = float(b.Q(row["work"]))
            assert abs(slope[0] * 5 * variance / 2 - expected) < float(
                b.Q(row["error"])
            )
            # Removing static means before squaring makes the response disappear.
            assert abs(d @ np.r_[0.0, np.tile([0.0, 0.0, 1 / 9], 3)]) < 1e-14
