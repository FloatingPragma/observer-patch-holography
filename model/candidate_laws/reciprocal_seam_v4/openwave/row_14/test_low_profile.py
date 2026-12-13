"""Check the charge and recovery claims independently of any assigned identities."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import low_profile as m

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
ERROR = 16e-8


def restore(bank):
    y = np.asarray(bank) / SAVED["unit"]
    out = np.diag(y[:6]).astype(complex)
    for k, (i, j) in enumerate(combinations(range(6), 2)):
        midpoint = (y[i] + y[j]) / 2
        out[i, j] = y[6 + 2 * k] - midpoint + 1j * (midpoint - y[7 + 2 * k])
        out[j, i] = out[i, j].conj()
    return out


def test_raw_frequencies_and_alternatives():
    for n in range(4):
        for name in ("N", "P"):
            all_pass = 0
            all_charge = 0
            for j in range(1, 4):
                row = SAVED["minority"][name + str(j)]["banks"][n]
                g = restore(row["pass_rates"])
                h = restore(row["charge_means"])
                all_pass += g
                all_charge += h
                assert np.linalg.eigvalsh(g)[0] > 6e-6 + ERROR
                if name == "P" and j != 2:
                    assert np.linalg.eigvalsh(h - 0.1 * g)[0] > 1.1 * ERROR
                elif name == "P":
                    assert np.linalg.eigvalsh(h + 0.05 * g)[-1] < -1.05 * ERROR
                elif j != 2:
                    assert np.linalg.eigvalsh(h + 0.14 * g)[-1] < -1.14 * ERROR
                else:
                    assert np.linalg.eigvalsh(h + 0.12 * g)[0] < -1.12 * ERROR
                    assert np.linalg.eigvalsh(h - 0.6 * g)[-1] > 1.6 * ERROR
            assert (
                np.linalg.eigvalsh(all_charge + 0.05 * all_pass)[0] < -3 * 1.05 * ERROR
            )
            assert np.linalg.eigvalsh(all_charge - 0.3 * all_pass)[-1] > 3 * 1.3 * ERROR


def test_alternative_geometry_and_layout():
    # Count directly by the ten possible holes and three weak slots per triple.
    actual = {}
    for label in SAVED["minority"]:
        charges = []
        for hole in range(10):
            x = np.delete(np.arange(10), hole)
            central = abs(9 * x - x.sum()) <= 18
            for weak in np.ndindex(3, 3, 3):
                q = np.ones(9, int)
                for k, b in enumerate(weak):
                    is_lower = (k + 1 == int(label[1])) == (label[0] == "P")
                    q[3 * k + b] = -3 * is_lower
                assert q.sum() == 3 * (label[0] == "P")
                charges.append(q[central].sum())
        actual[label] = charges
        assert min(charges) < 0 < max(charges)
        assert abs(sum(charges) / 810 - SAVED["minority"][label]["flat_mean"]) < 1e-12
    assert [sum(c) // 18 for c in actual.values()] == [-13, 26, -13, 32, -7, 32]
    for label, item in SAVED["interior_thirds"].items():
        assert item["per_address"] == sum(
            c.count(int(label[1:])) for k, c in actual.items() if k[0] == label[0]
        )


def test_recovery_margins():
    swaps, det = m.p.e.projection()
    tag = m.receiver()
    for j in (0, 2, 4):
        assert np.linalg.norm(swaps[j] @ tag - tag) < 1e-13
    assert abs(tag @ det) < 1e-13
    for group, target in [("minority", 1e-7), ("interior_thirds", 2e-7)]:
        for row in SAVED[group].values():
            assert len(row["minimum"]) == 2
            assert min(row["minimum"]) > (np.sqrt(target) + 2e-5) ** 2
            assert 1 - (2e-5) ** 2 / target >= 0.996 - 1e-14


def test_replay():
    check(m.read(), SAVED)
