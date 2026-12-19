"""Check provenance, the active rule, its forecasts and the consent edge case."""

from copy import deepcopy
from itertools import product
import json

import numpy as np
import pytest

from . import law, records, response, run
from .relay import prepare, turn, run as route_run


def test_limits():
    # All nine possible incoming pairs. Strict repairs never use a spare.
    pair = np.array([[0, 1]])
    levels = [(np.array([0]), np.array([0]))]
    for a, b in product(range(3), repeat=2):
        values = [(a + b + i) // 2 - a for i in range(2)]
        expected = response.forecast(pair, levels, np.array([[a, b]]))
        assert expected.item() == sum(values) / 2 == (b - a) / 2
        assert sum(x * x for x in values) == abs(a - b)
        for c in (-1.7, 0, 1.7):
            np.testing.assert_allclose(
                ((a - b) * c - abs(a - b) / 2),
                -sum((2 * c + x) * x for x in values) / 2,
            )


def test_manifest():
    for folder, digest, panels in [
        (
            records.ROOT,
            "d98f9f641a3edb31a84e1ee5315ad653f20b54c4e540db47fe5765bb235d4af5",
            48,
        ),
        (
            turn.ROOT,
            "2670f006ac0111930e94a05b2dfe36566d5eae247438df92d95d6640d3c7b571",
            24,
        ),
    ]:
        assert records.booking.digest(folder / "manifest.json") == digest
        m = json.loads((folder / "manifest.json").read_bytes())
        assert m["kernel_sha256"] == run.replies.KERNEL_HASH
        assert m["collider"] == run.booking.KERNEL
        assert m["plan"] == records.booking.digest(records.HERE / "PLAN.md")
        assert len(m["cases"]) == panels
        if panels == 24:
            assert m["relay_plan"] == records.booking.digest(prepare.HERE / "PLAN.md")
            assert json.loads(json.dumps(route_run.settings())) == m["interventions"]
        else:
            assert {
                f"{p}/L2-{s}/{a}"
                for p in ["shuttle", "spindle"]
                for s in run.SEEDS
                for a in run.POLARITY
            } == set(m["cases"])


def test_tampering():
    root = records.ROOT
    k = "shuttle/L2-117093/quiet"
    pin = json.loads((root / "manifest.json").read_bytes())["cases"][k]
    info, tape, _, _ = records.receive(root, k, pin)
    assert "seed" not in info
    with pytest.raises(ValueError, match="priority"):
        bad = deepcopy(tape)
        bad["lab"][1, 0] = bad["lab"][1, 0, ::-1].copy()
        records.verify(info, bad)
    with pytest.raises(ValueError, match="priority"):
        records.verify(info, {**tape, "close": -tape["close"]})
    with pytest.raises(ValueError, match="wrong winner"):
        records.verify(info, {**tape, "lo": tape["hi"], "hi": tape["lo"]})
    with pytest.raises(ValueError, match="incorrect stop"):
        records.verify({**info, "stop_flags": [3] * (info["passes"] + 1)}, tape)
    # A pure change of the independent opening averages preserves all choices.
    records.verify(info, {**tape, "lo": tape["lo"] + 4, "hi": tape["hi"] + 4})
    assert not np.array_equal(tape["lab"][0], tape["lab"][1])


def test_arbitrary_start():
    for fixed in (False, True):
        original = law.simulate(0, 38, 0, fixed=fixed)
        replay = law.simulate(0, 38, 0, fixed=fixed, late=True)
        assert original[0] == replay[0]
        for part, check in zip(original[1:], replay[1:], strict=True):
            for k in part:
                np.testing.assert_array_equal(part[k], check[k])
        for panels in (original, replay):
            run.versions.audit(*panels)
            if not fixed:
                records.verify(*panels[:2])
    for seed in range(100):
        if (
            len(
                set(
                    np.array([0, 1, 1, 1, 1, 1, 2])[
                        np.random.default_rng(seed).integers(7, size=20)
                    ]
                )
            )
            < 3
        ):
            initial = law.simulate(0, seed, 0)
            if initial[0]["passes"] == 0:
                run.versions.audit(*initial)
                info, tape, _, _ = records.deliver(*initial, 0)
                assert info["passes"] == 0 and tape["lab"].shape == (0, 20, 3)
                break
    else:
        pytest.fail("untested initial consent")


def test_witness():
    data = turn.compare()
    assert data["a"] == data["sham"]
    assert data["a"]["gain"] == [0, -1, 0] and data["b"]["gain"] == [0, 0, -1]
    assert data["a"]["order"] == [55, 134, 61] and data["b"]["order"] == [55, 61, 134]
    assert data["a"]["forecast"] == [-0.5, -63 / 256, -63 / 512]
    assert data["b"]["forecast"] == [-0.5, -63 / 512, -63 / 256]
    np.testing.assert_allclose(
        data["a"]["opening_differences"], data["b"]["opening_differences"]
    )
    gap = data["a"]["chance_134_before_61"] - data["b"]["chance_134_before_61"]
    # The opening on label 14 sees the field at the end of 13.
    # Its noiseless forecast difference must match both coupled reports.
    a, b = data["a"], data["b"]
    np.testing.assert_allclose(
        np.subtract(a["pre_noise"], b["pre_noise"]),
        np.subtract(a["score"], b["score"]),
        atol=1e-12,
    )
    assert 0.0095 < gap < 0.0097
