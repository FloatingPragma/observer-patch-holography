"""Check the fixed comparison on both classes and expose its limits."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import compact_readout as r
from .test_fragment_shape import certify

SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(r.read(), SAVED)
    assert SAVED["unit"] == 10**10
    assert SAVED["holders"][2:4] == [1557806147, 1557806144]
    assert SAVED["holders"][8:10] == [1557806848, 1557806851]
    assert max(map(abs, r.POINTS.values())) == 500


def test_both_schedules():
    for t in range(44, 81, 4):
        for name in ("free", "monitored"):
            bank = SAVED["means"][str(t)][name]["score"]
            if 48 <= t <= 76:
                certify([-v for v in bank], 5_700_000, sp.eye(6)[:, :3])
                certify(bank, 5_900_000, sp.eye(6)[:, 3:])
            # One retrospective threshold also includes the two extra ages.
            certify([-v for v in bank], -1_100_000, sp.eye(6)[:, :3])
            certify(bank, 5_400_000, sp.eye(6)[:, 3:])
    failed = r.forms.recover(SAVED["means"]["80"]["monitored"]["score"])[:3, :3]
    v = np.array([8, -4, 1 + 1j])
    assert (v.conj() @ failed @ v).real > 0.0001 * np.vdot(v, v).real


def test_charge_alone():
    # At one stop in a single schedule the P_A mean lies between two N
    # means, both before and after dividing by the compact pass rate.
    bank = SAVED["means"]["76"]["free"]
    q, h = (r.forms.recover(bank[k]) for k in ("charge", "pass"))
    e = np.eye(6)
    probes = (e[0], e[3], (e[0] - e[1]) / np.sqrt(2))

    def means(m):
        return np.array([(v @ m @ v).real for v in probes])

    assert min(np.diff(means(q))) > 0.0008
    assert min(np.diff(means(q) / means(h))) > 0.0019
