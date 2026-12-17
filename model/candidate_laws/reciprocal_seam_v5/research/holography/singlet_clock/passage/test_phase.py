"""All second arrivals and an independent check before discarding the other charges."""

import json

import numpy as np
import pytest

from . import audit, forecast as f, leading, phase, sampling, transfer


def stored():
    return json.loads((transfer.HERE / "phase.json").read_bytes())


@pytest.mark.parametrize("o", (0, 1))
def test_past_cone(o):
    # Include the off-diagonal matrix elements between all ten launches.
    np.testing.assert_allclose(audit.full(o), audit.reduced(o), rtol=0, atol=1e-11)


def test_second_arrival():
    data = stored()
    assert sampling.reproduce("phase", phase.report) == data
    for o, row in enumerate(data["runs"]):
        counts = np.asarray(row["counts"])
        assert counts.shape == (2, 4, 20, 9, 3)
        assert np.all(counts.sum(axis=-1) == leading.N)
        s = f.score(row)
        assert s["control"].max() < f.RADIUS
        assert s["distance"].min() > .0029
        assert s["distance"][:, -1].max() < .008
        assert s["errors"].shape == (19, 8)
        assert np.all(s["errors"] < s["limits"])
        assert s["errors"][:, -1].max() < .000025
        assert s["limits"][:, -1].max() < .00078
        # A retained sign eliminates the useful phase reference too.
        with pytest.raises(ValueError):
            f.predict(f.contrast(counts[1, :, 0, :, 0]), f.contrast(counts[1, :, 1:, 0, 0]))
        z = f.contrast(counts[0, :, :, :, 0])
        h = phase.effects(o, 1, 5)[:, 0, 1, 0]
        ratio = h/h[0]
        # Independently supplied calibration, including the first case.
        assert (abs(z-z[:, :1]*ratio) <= (1+abs(ratio))*f.RADIUS).all()
        # The detector contrast has significant phase as well as magnitude.
        assert np.max(abs(z[:, -1]-z[:, 0]*abs(ratio[-1]))) > .001
