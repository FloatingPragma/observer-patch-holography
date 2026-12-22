"""Independent booking/rotation checks and source-specific detector regressions."""

import gzip
from itertools import product
import json

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell

from ...observer_metrology.electron_spin import __main__ as charged
from . import __main__ as receipt
from . import instrument as meter


def proj(v):
    return np.outer(v, v.conj())


def algebraic_turn(a, b):
    v, w = law.port_vectors()[0][[a, b]]
    axis = -law.THETA * (np.sqrt(2) * (v + w) / 4 + np.cross(v, w) / 4)
    return Rotation.from_rotvec(axis).as_matrix()


def test_geometry_and_registered_turn():
    paths = meter.routes()
    assert {len(p) - 1: sum(len(q) == len(p) for q in paths) for p in paths} == {
        2: 10,
        3: 10,
    }
    assert len({p[-1] for p in paths if len(p) == 3}) == 5
    assert len({p[-1] for p in paths if len(p) == 4}) == 1
    for p in paths:
        for a, b in zip(p, p[1:]):
            assert b in cell().neighbours[a]
            np.testing.assert_allclose(
                meter.turn(a, b), algebraic_turn(a, b), atol=3e-15
            )


def compare_pure_contact_to_two_step_formula(path, terminal, pole):
    """A matched source never books the first contact. An opposite one books half."""
    a, b, c = path
    u, v = algebraic_turn(a, b), algebraic_turn(b, c)
    t = proj(terminal)
    first, turned = proj(pole), proj(u @ pole)
    # Bookings use trace on distinct copies. For a pure pair the two
    # equal-stock signs are positive and only the cross minus books.
    delta_last = (np.trace((turned - first) @ t).real) / 4
    hit = np.trace(t @ v @ t @ v.T).real
    return delta_last * (hit - 1)


def test_chiral_positive_and_balanced_relay():
    _, _, pole, _ = charged.source()
    for p in meter.routes():
        if len(p) != 3:
            continue
        head = meter.body(p[-1])
        expected = compare_pure_contact_to_two_step_formula(p, head, pole)
        measured = []
        for arm in ("positive_relay", "negative_relay"):
            simulated = []
            for v in (pole, pole.conj()):
                h = meter.ensemble(p, arm, head, v, pole)
                t = meter.probabilities(h, v, head, pole, "return")
                simulated.append(t[:, :, 0].sum())
            measured.append(simulated[0] - simulated[1])
        np.testing.assert_allclose(measured, [expected, -expected], atol=2e-14)
        assert abs(expected) > 2e-4


def stock_probabilities(a, b):
    return np.array(
        [(1 - np.trace(x @ y).real) / 2 for x, y in ((a, a), (b, b), (a, b))]
    )


def test_revisited_real_mixed_collar_with_a_distant_chiral_station():
    _, _, pole, _ = charged.source()
    mix = np.diag([0.2, 0.3, 0.5])
    start = {0: proj(pole), 1: mix, 5: mix[::-1, ::-1], 9: 0.7 * proj(pole) + 0.3 * mix}
    flipped = start.copy()
    flipped[0] = start[0].conj()
    branches = [(start, flipped)]
    for a, b in ((0, 1), (1, 9), (9, 5), (5, 0), (1, 0)):
        next_branches = []
        for original, changed in branches:
            p = stock_probabilities(original[a], original[b])
            q = stock_probabilities(changed[a], changed[b])
            for bits in product((0, 1), repeat=3):
                np.testing.assert_allclose(
                    np.prod(np.where(bits, p, 1 - p)),
                    np.prod(np.where(bits, q, 1 - q)),
                    rtol=0,
                    atol=1e-15,
                )
            for turn in (np.eye(3), algebraic_turn(a, b)):
                pairs = []
                for before in (original, changed):
                    after = before.copy()
                    for k in (a, b):
                        after[k] = turn @ before[k] @ turn.T
                    pairs.append(after)
                for k in pairs[0]:
                    target = pairs[0][k].conj() if k == 0 else pairs[0][k]
                    np.testing.assert_allclose(pairs[1][k], target, atol=1e-15)
                next_branches.append(pairs)
        branches = next_branches


def test_count_envelopes_and_exchange_sensitivity():
    records = json.loads(
        gzip.decompress((receipt.HERE / "counts.json.gz").read_bytes())
    )
    for station in records:
        for path, probe, arm, analyzer, a, b in station:
            positive, negative = (
                receipt.estimate(x, len(path) - 1, analyzer) for x in (a, b)
            )
            difference, margin = receipt.minus(positive["remote"], negative["remote"])
            if arm == "real_relays":
                assert abs(difference) < margin
            if (
                arm in ("positive_relay", "negative_relay")
                and probe == "linear"
                and analyzer == "return"
            ):
                assert abs(difference) > margin
            if (
                arm == "exchange_control"
                and probe == "linear"
                and analyzer == "helicity"
            ):
                assert difference - margin > 1.25
