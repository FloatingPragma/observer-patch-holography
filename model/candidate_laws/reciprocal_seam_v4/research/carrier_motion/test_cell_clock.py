import json

import numpy as np
import pytest
from flint import acb, acb_mat, arb, ctx

from . import cell_clock as c

OUT = json.loads((c.w.HERE / "cell_clock.json").read_bytes())


def test_clock():
    fresh = c.make()
    assert fresh["matched"] == OUT["matched"]
    assert np.allclose(
        fresh["common_duration"], OUT["common_duration"], rtol=0, atol=1e-8
    )
    _, _, _, labels = c.w.apparatus()
    slots = (labels == 1) / np.sqrt(20)
    z, v = np.linalg.eig(slots.T @ c.w.calibrated_period() @ slots)
    w = abs(v[6]) ** 2
    i, j = np.argsort(-w)[:2]
    step = abs(np.angle(z[i] / z[j])) / np.log(w[i] / w[j])
    lo, hi = fresh["common_duration"]
    assert 0.67822 < lo < step < hi < 0.68220
    for obs in fresh["receivers"]:
        assert obs["nearest_wrong_origin"] > 0.125 > obs["phase_radius"]
        assert obs["other_pair_reversed"][0] > 6
        assert abs(obs["from_19_monitored"][1] - obs["held"][1]["prediction"]) > 0.02


def test_blinded():
    for series, reset, truth, *_ in c.raw()[1]:
        renamed = {f"x{i}": series[k] for i, k in enumerate(reversed(series))}
        assert c.read(renamed, reset)["dates"] == {
            f"x{i}": truth[k] for i, k in enumerate(reversed(series))
        }
        a, b = list(series)[:2]
        series[b] = series[a]
        with pytest.raises(ValueError, match="origin"):
            c.read(series, reset)


def test_exact_forward():
    _, s, _, labels = c.w.apparatus()
    pos = (labels == 1).argmax(1)
    cost = (np.asarray(s.fluxes, dtype=int) ** 2).sum(1)
    reps = [np.flatnonzero(pos == i)[0] for i in range(7)]
    assert np.array_equal(cost, cost[reps][pos])
    with ctx.workprec(140):
        U = acb_mat(np.eye(7, dtype=int).tolist())
        for layer in s.layers:
            M = acb_mat(7, 7)
            for i, r in enumerate(reps):
                M[i, i] = acb(0, -arb(int(cost[r])) / 108)
                for gate in layer:
                    j = int(pos[s.swaps[gate][r]])
                    assert all(
                        pos[s.swaps[gate][a]] == j for a in np.flatnonzero(pos == i)
                    )
                    M[i, i] -= acb(0, arb.pi() / 4)
                    M[i, j] += acb(0, arb.pi() / 4)
            U = M.exp() * U

        # Independent forward enclosure of the selected modular conversion.
        Z, R = U.eig(right=True)
        weights = [
            abs(R[6, i]) ** 2 / sum(abs(R[t, i]) ** 2 for t in range(7))
            for i in range(7)
        ]
        i, j, k, *rest = sorted(range(7), key=weights.__getitem__, reverse=True)
        assert weights[i] > weights[j] > weights[k] > max(weights[r] for r in rest)

        def duration(r):
            return abs((Z[i] / Z[r]).arg()) / (weights[i] / weights[r]).log()

        assert OUT["common_duration"][0] < duration(j) < OUT["common_duration"][1]
        assert duration(k) > OUT["common_duration"][1]

        def prob(n, i, j):
            return abs((U**n)[i, j]) ** 2

        for site, (series, reset, truth, y, _, later, _) in zip(
            c.w.HOMES, c.raw()[1], strict=True
        ):
            indexed = {
                c.WAIT + truth[tag] + i: value
                for tag in series
                for i, value in enumerate(series[tag])
            }
            indexed.update(dict(enumerate(y, c.SELECT)))
            indexed[c.FUTURE] = later
            assert all(
                abs(prob(n, site, 6) - arb(int(value)) / c.SCALE) < c.EPS
                for n, value in indexed.items()
            )
            if reset:
                hit = prob(1, site, 6)
                assert abs(hit - arb(reset[0]) / c.SCALE) < c.EPS
                assert all(
                    abs(prob(n, site, site) * hit - arb(int(value)) / c.SCALE) < c.EPS
                    for n, value in enumerate(reset[1], c.WAIT)
                )
