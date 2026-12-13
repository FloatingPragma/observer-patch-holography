"""Read the long flight using only sign changes and two endpoint questions."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import cycle_work as work

HERE = Path(__file__).parent
DATA = json.loads((HERE / "cycle_work.json").read_bytes())


def records():
    raw = (HERE / "late_cost.json").read_bytes()
    assert sha256(raw).hexdigest() == DATA["flight_sha256"]
    visit = json.loads(raw)
    for k in ("holders", "priorities", "layers", "manifest", "column", "block_sweeps"):
        assert visit[k] == DATA[k]
    assert DATA["unit"] == 10**11 and DATA["block_sweeps"] == 20
    sign = np.array(DATA["signs"]) / DATA["unit"]
    end = np.array(DATA["ends"]) / DATA["unit"]
    for x in [sign, end]:
        assert (x >= 0).all() and (x <= 1).all()
    electric = end[:, 0] * 244 / 108
    active = electric + end[:, 1] * 3 * np.pi / 2
    return sign, electric, active, visit


def test_readings():
    work.verify(work.read(), DATA)
    rates, e, h, _ = records()
    sizes = np.array(list(map(len, DATA["layers"])))
    assert sizes.tolist() == [3, 4, 3, 1]
    before, after = rates.transpose(2, 1, 0) * sizes[:, None]
    # Test every 20-sweep bank. Work through the last switch requires
    # the next first sign in place of the initial one.
    start = before.copy()
    end = np.array(DATA["ends"])[:, 1] / DATA["unit"]
    start[0] += 3 * np.diff(end) / 20
    increments = 20 * np.pi / 2 * (before - after).sum(axis=0)
    switches = 20 * np.pi / 2 * (np.roll(start, -1, axis=0) - after).sum(axis=0)
    np.testing.assert_allclose(np.diff(e), increments, rtol=0, atol=2e-9)
    np.testing.assert_allclose(np.diff(h), switches, rtol=0, atol=2e-9)
    assert max(abs(np.cumsum(increments) - (e[1:] - e[0]))) < 6e-9
    assert min(abs(np.diff(e))) > 2e-6 * 244 / 108
    assert min(abs(np.diff(h))) > 2e-6 * (244 / 108 + 3 * np.pi / 2)
    assert (np.diff(e) > 0).sum() == 51 and (np.diff(h) > 0).sum() == 53
    assert (np.diff(e) * np.diff(h) < 0).sum() == 46
    assert abs(h[-1] - h[0] - 0.70476392) < 1e-8
    assert abs(e[-1] - e[0] - 0.09859280) < 1e-8
    assert abs(sum(abs(np.diff(h))) - 2.44416278) < 1e-8
    assert abs(np.diff(h)[20] + 0.04753810) < 1e-8
    assert abs(np.diff(e)[20] - 0.00718536) < 1e-8


def test_corrected_cost():
    _, _, h, visit = records()
    independent = json.loads((HERE / "continuous_split.json").read_bytes())
    for k in ("holders", "priorities", "layers", "manifest"):
        assert visit[k] == independent[k]
    for row in independent["divisions"]:
        if row["left"] != 6:
            assert row["sums"][2] - 0.00022 > 3.52
    assert sum(independent["stationary_six"]) + 0.00022 < 3.482
    n = np.arange(20, 2001, 20)
    mean = (np.array(visit["means"]).sum(1) * 32 / visit["unit"]).cumsum() * 20 / n
    assert 244 / 108 + 4 * np.pi / 2 < 8.55
    assert 2e-6 * (244 / 108 + 3 * np.pi / 2) < 0.000014
    top = mean + 0.000128 + (abs(h[1:] - h[0]) + 0.000014) / n
    # Noncentral divisions: the 4-sweep floor minus the largest possible debit.
    assert max((top + 8.55 / n)[:61]) < 3.487
    # Central division: compare with the two signs on both halves.
    assert top[0] < 2.675 and max(top[1:60]) < 3.467 and top[60] < 3.4792
    # Even an arbitrary bounded active endpoint convention fails later.
    assert min((mean - 0.000128 - 8.55 / n)[61:]) > 3.4847
