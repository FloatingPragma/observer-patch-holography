"""Same charge probabilities, with and without the cell sign references."""

import json

import numpy as np

from . import spatial_gap as s


def test_last_cell_phase_and_local_analyser():
    count = 0
    for source in json.loads(s.INPUT.read_bytes())["sources"]:
        for row in source["settings"]:
            if row["pattern"] != "uniform":
                continue
            count += 1
            u = s.step(*s.guide(source, row))
            # The first receiver has no predecessor in the last cell.
            np.testing.assert_allclose(u[2:4, 6:], 0, rtol=0, atol=1e-14)
            flip = np.repeat([1, 1, 1, -1], 2)
            base, changed, lost, local = [], [], [], []
            for tilt in s.TILTS:
                w, obs = s.shoot(u, tilt)
                base.append((w, obs))
                # Flip the launch on seats 6,7 only. Both sites in each
                # cell receive the same phase, preserving even the local ray.
                launch = np.kron((-np.exp(-tilt)) ** np.arange(4), s.RAYS)
                np.testing.assert_array_equal(abs(launch * flip), abs(launch))
                alt = s.shoot(u * flip, tilt)[1]
                np.testing.assert_allclose(alt[0], obs[0], rtol=0, atol=1e-14)
                changed.append((w, alt))
                # A fair unread sign requires averaging rates before inversion.
                lost.append((w, (obs + alt) / 2))
                # Separately erase the within-cell output sign. This keeps
                # every site count and averages opposite X and Y analysers.
                z = np.tile([1, -1], 4)[:, None]
                reversed_sign = s.shoot(z * u, tilt)[1]
                ix = [0, 1, 6, 7]
                np.testing.assert_allclose(
                    reversed_sign[:, ix], obs[:, ix], rtol=0, atol=1e-14
                )
                local.append((w, (obs + reversed_sign) / 2))

            assert s.judge(base)["accepted"]
            # At the reserved zero tilt the prediction is the fitted
            # intercept. Both full and random last-cell flips leave it fixed.
            assert s.TILTS[-1] == 0
            for trial, margin in ((changed, 0.4996), (lost, 0.2091)):
                fit = s.infer(*(s.trace_interval(a[0], b[0]) for a, b in trial[:2]))
                w, obs = trial[-1]
                held = s.trace_interval(w[1], obs[1])
                assert fit[0, 1] - held[2] > margin
            for trial in (changed, lost, local):
                result = s.judge(trial)
                assert not result["accepted"] and "bounds" not in result
                assert result["largest_miss"] > 0.0022
    assert count == 36
