"""Full rank of the two overlapping pair records and a conditional timing test."""

from math import log, pi

import numpy as np

from . import reciprocal_radar as r
from ...research.free_records.box import cli
from ...source import check_chart

a, d = r.a, r.d
STEP = 1 / 412


def comparison(weight, branches, visits, g):
    sym, low, high = branches
    # Keep the symmetric subspace always, the two mixed branches together
    # on one of 'weight' equally probable draws. Forget the draw after acceptance.
    size = 10 * weight + 16
    admitted = 10 * weight * sym + 8 * (low + high)
    ref = admitted / size
    p = 8 / size
    slope = log((1 - p) / (2 * p))
    for j in (0, 1):
        delta = a.pair(ref, j)
        np.testing.assert_allclose(
            delta, (1 - p) * a.EVEN / 6 + p * a.ODD / 3, rtol=0, atol=1e-14
        )
        np.testing.assert_allclose(
            -a.hermitian_log(delta),
            log(6 / (1 - p)) * a.PAIR + slope * a.ODD,
            rtol=0,
            atol=1e-13,
        )
    _, shifts = r.v.prepare()
    data = []
    for i, j in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
        trial = ref + STEP * (i * shifts[0] + j * shifts[1])
        assert np.linalg.eigvalsh(trial)[0] > -1e-14
        pulses = [r.v.detect(a.pair(trial, t), t, visits)[-1] for t in (0, 1)]
        rates = [float(4 * (tag - silent) - 1 / 3) for silent, tag in pulses]
        np.testing.assert_allclose(
            rates, [p + STEP * i, p + STEP * j], rtol=0, atol=2e-14
        )
        repeat = d.repeat(trial, visits[0])
        assert abs(3 - 4 * repeat - rates[0]) < 1e-13
        echoes = []
        for sender in (16, 12):
            row = r.survey(trial, visits, sender)
            assert abs(1 / 3 + 4 * (row[1, -1] - row[0, -1]) - rates[0]) < 1e-13
            echoes.append(row.tolist())
        data.append(
            dict(
                shift=[i, j],
                repeat=repeat,
                endpoint_controls_and_tags=np.array(pulses).tolist(),
                radar_16_12=echoes,
                odd=rates,
                action_A=2 * g * rates[0],
            )
        )
    return dict(
        draws=weight,
        admission=size / (27 * weight),
        odd=p,
        even_odd_exterior_pass=[(size - 8) / (18 * weight), 8 / (9 * weight)],
        slope=slope,
        endpoint_residual=pi * g - slope,
        required_mean_x_one_minus_x=(slope / (pi * g) - 1) / 2,
        trials=data,
    )


def read(mounted=False):
    check_chart(mounted)
    src = r.read(mounted)
    visits = a.layer_matrices()
    f, _, _, _ = d.setup(visits)
    projectors = list(d.branches(f))
    return dict(
        **{k: src[k] for k in ("release", "seed", "manifest_sha256", "holders", "g")},
        step=STEP,
        comparisons=[comparison(w, projectors, visits, src["g"]) for w in (1, 18, 19)],
        proper_radius=None,
        stress_distribution=None,
        area=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
