"""Try to break the local instruments or their calibration."""

import json
from pathlib import Path
import numpy as np
from flint import fmpq as Q
import pytest
from ..hinge import law
from ..hinge.screen import Screen
from . import kernel, reader, prepare, trial


def test_replay():
    got = trial.survey()
    if got != json.loads(Path(__file__).with_name("phases.json").read_text()):
        pytest.fail("Changed Hinge Votes reports or calibration")
    reports = [h for run in got for c in run["trials"] for h in c["reports"]]
    assert sum(h["held"] for h in reports) == 109
    for h in reports:
        for k, r, i in (("low", 433, 92), ("high", -47, 136)):
            assert list(map(Q, h[k]["step"])) == [Q(r, 625), Q(i, 625)]
            assert Q(h[k]["minimum"]) > 4 * Q(32, 131072) ** 2


def test_repair_inversion():
    s = Screen(0)
    opening = law.opening(s, 1971)
    for root in (0, 7):
        settled, launch = kernel.launch(s, opening, root)
        mask = law.votes(s, opening) < 0
        assert np.array_equal(prepare.prescribe(s, settled, mask, root), opening)
        assert np.array_equal(launch, 2 + mask[s.homes].astype(int))
        mask[0] ^= True
        with pytest.raises(ValueError, match="Infeasible"):
            prepare.prescribe(s, settled, mask, root)
        data, _, error = kernel.release(s, opening, 3, root)
        check = kernel.independent(s, opening, root, None)
        for group in data:
            full = next(check)
            assert np.all(abs(full[:, :, :3] - group) <= error)
            assert (full**2).sum() == 5 * (launch**2).sum()


def test_reject_undefined_or_ambiguous():
    with pytest.raises(ValueError, match="No corner contrast"):
        reader.high(np.zeros((3, 3)), None)
    with pytest.raises(ValueError, match="Uncalibrated"):
        reader.low(np.ones(3), None)
    with pytest.raises(ValueError, match="No phase"):
        reader.fourth((0, 0), 24)
    first = np.array([Q(7), Q(-7), Q(7)])
    z = reader.fourth(reader.low(first, first), 24)
    assert reader.lookup(reader.low, 24, first, [z, z], first) == [1, 2]
    with pytest.raises(ValueError, match="No unique"):
        trial.grid(first, Q(1, 2))
    with pytest.raises(ValueError, match="Outside"):
        trial.grid(first / 2, Q(0))


def test_exact_detector_errors():
    # Exhaust both endpoints on every independent input for each sign pattern.
    from itertools import product

    for b in product((-1, 1), repeat=3):
        if abs(sum(b)) != 1:
            continue
        for read, d, ref, limit in (
            (reader.low, 24, np.array(b) * Q(7), 2),
            (reader.high, 21, np.outer([2, -1, -1], b) * Q(1), 4),
        ):
            for e in product((-1, 1), repeat=ref.size):
                err = np.array(e, dtype=object).reshape(ref.shape) * Q(1)
                x, y = read(ref, err)
                assert x * x + d * y * y < limit**2
