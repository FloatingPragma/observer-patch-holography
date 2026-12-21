"""An overflow on a coherent pair and on complete settlements."""

from copy import deepcopy
import numpy as np
import pytest
from ..unison_induction.apparatus import Setting
from ..unison_induction import law as induction
from ..unison_induction.records import forecast
from .law import Carry, settle, receive
from .release import Opening, read


def test_observe_only_the_excess():
    # A superposition with three circulations. Only the positive
    # circulation crosses the boundary for a negative launch.
    links = np.array([[0, 1], [1, 2], [0, 2]])
    peers = [[1, 2], [0, 2], [0, 1]]
    loop = ((0, 1), (1, 1), (2, -1))
    inverse = tuple((k, -m) for k, m in loop)
    phase = np.repeat(np.eye(5)[None], 3, 0)
    layer = [np.array([[0], [0], [1], [0], [0]])]
    seen = set()
    for seed in range(16):
        inst = Carry(
            np.array([2, 1, 1]), np.array([1, 0, 0]), np.random.default_rng(seed), "minus", links
        )
        inst.psi = {(0, loop): 1 / np.sqrt(2), (0, ()): 0.5j, (0, inverse): 0.5}
        inst.verify()
        inst.contact(layer, np.arange(3), np.array([[68], [52], [40]]), phase, phase)
        extra, record = inst.carry(peers)
        seen.add(int(extra[0]))
        assert record[0, 0] == -record[1, 0] == extra[0]
        if extra[0]:
            assert list(inst.psi) == [(1, ((0, -1), (1, 1), (2, -1)))]
        else:
            assert len(inst.psi) == 2
            assert inst.psi[1, ((0, 1),)] / inst.psi[1, ((1, -1), (2, 1))] == pytest.approx(1j)
        inst.verify()
    assert seen == {0, 3}


def test_complete_reverse_and_mirrored_carry():
    a, b = [settle(1, 2000572, arm, fixture=Opening()) for arm in ("minus", "plus")]
    values = read(a, "minus")
    other = read(b, "plus")
    assert values["target"] == other["target"] == 25
    assert values["carry"] == other["carry"] == 6
    assert other["source"] - values["source"] == pytest.approx(2)
    assert other["arrival"] - values["arrival"] == pytest.approx(2)
    np.testing.assert_array_equal(a[1]["lab"][:, :, 6:], -b[1]["lab"][:, :, 6:])
    c = deepcopy(a)
    k = tuple(np.argwhere(c[1]["lab"][:, :, 6:] != 0)[0])
    c[1]["lab"][k[0], k[1], 6 + k[2]] = 0
    with pytest.raises(ValueError, match="carry mismatch"):
        receive(c, "minus")


def test_charge_cut_requires_the_declared_source():
    from ..unison_twin.routes import Trip

    # A valid Carry return to the launch at 1 cannot measure transport from 0.
    sample = settle(0, 2000571, fixture=Trip("back1"))
    record = receive(sample, "minus")
    assert record["lab"][0, 1, 4] == 1 and record["hands"][-1, 1] == 1
    with pytest.raises(ValueError, match="one-pair launch"):
        read(sample, "minus")


def test_no_overflow_preserves_the_two_paths():
    cfg = Setting("left", True)
    base = induction.settle(0, 2000544, fixture=cfg)
    case = settle(0, 2000544, fixture=cfg)
    d = receive(case, "minus")
    assert not d["lab"][:, :, 6:].any()
    assert forecast(d, cfg.delay, -1)["same"]
    for k in ("rate", "close", "lo", "hi"):
        np.testing.assert_array_equal(base[1][k], case[1][k])
    np.testing.assert_array_equal(base[2]["hand"], case[2]["hand"])
