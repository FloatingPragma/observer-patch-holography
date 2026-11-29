import json
import math
from itertools import product

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.passive_reference import (
    bench,
)
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.passive_reference.__main__ import (
    HERE,
)

DATA = json.loads((HERE / "results.json").read_bytes())


def test_before_read_reset_empties_material_and_retains_the_observed_raw_hand():
    original = json.loads((HERE.parent / "results.json").read_bytes())
    for i, lab in enumerate(DATA["labs"]):
        for port, arms in lab.items():
            for title, arm in arms.items():
                bins = np.asarray(
                    arm[
                        "native_contact_store_idle_then_fired_material_store_counts_then_refused"
                    ]
                )
                assert sum(bins) == bench.SHOTS
                assert not bins[:-1].reshape(2, 3, 3)[:, :, :2].any()
                stops = arm["unmeasured_source_to_external_store"]
                hands = []
                for n, response in stops.items():
                    counts = response["material_store_counts_then_refused"]
                    assert sum(counts) == bench.SHOTS and sum(counts[:6]) == 0
                    if title == "unfiltered":
                        lo, hi = response["gain_interval_in_rungs"]
                        assert lo <= 1 <= hi
                        rows = response["stored_angular_hand_XY"]
                        assert all(sum(row) == bench.SHOTS for row in rows)
                        z = complex(
                            *[(p - m) / (p + m + other) for p, m, other, _ in rows]
                        )
                        radius = math.asin(
                            2 * math.sqrt(bench.LOG / bench.SHOTS) / abs(z)
                        )
                        hands.append((int(n), z, radius))
                if title == "unfiltered":
                    (_, a, da), (_, b, db) = sorted(hands)
                    advance = abs(np.angle(b * a.conjugate()))
                    c, d = original["labs"][i]["ports"][port]["clock"]["raw"][
                        "rate_per_radar_period_99"
                    ]
                    assert max(c, advance - da - db) <= min(d, advance + da + db)


def test_every_receipt_includes_refusals_and_the_work_assay_separates_references():
    comparisons = 0
    for lab in DATA["labs"]:
        for arms in lab.values():
            for name, section in arms.items():
                bins = section[
                    "native_homogeneous_idle_plusminus_active_plusminus_refused"
                ]
                assert sum(bins) == bench.SHOTS
                if name not in ("tracial", "heated_lowest"):
                    assert sum(bins[2:4]) == 0
                if name == "tracial":
                    assert abs(sum(bins[2:4]) / sum(bins[:4]) - 8 / 27) < 0.0001
                if name == "heated_lowest":
                    assert abs(sum(bins[2:4]) / sum(bins[:4]) - 15 / 64) < 0.0001
                for gate, row in section[
                    "tpm_initial_terminal_counts_then_refused"
                ].items():
                    comparisons += 1
                    assert sum(row) == bench.SHOTS
                    val, lo, hi = bench.extracted(row)
                    if name == "tracial" or (
                        gate.startswith("native/")
                        and name in ("axial", "unfiltered", "tilted_real")
                    ):
                        assert lo <= 0 <= hi
                    if name == "lowest":
                        assert val <= 0 and lo <= 0
                    if gate == "external/210" and name in ("axial", "lowest"):
                        assert val == (1 if name == "axial" else -1)
            assert (
                arms["upper"]["work_in_fixed_rungs"]["native"][
                    "greatest_extraction_lower"
                ]
                > 1.01
            )
    assert comparisons == 1088


def test_lifting_bistochastic_and_energy_conserving_on_all_21_slots():
    rng = np.random.default_rng(356)
    u, _ = np.linalg.qr(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    pulse = bench.lift(u)
    t = np.abs(pulse) ** 2
    assert np.allclose(t.sum(axis=1), 1) and np.allclose(t.sum(axis=0), 1)
    energy = bench.RUNG * (bench.LEVELS[:, None] + np.arange(bench.D)).ravel()
    assert np.allclose(energy[:, None] * pulse, pulse * energy[None, :])
    for j, k in product(range(3), repeat=2):
        dst = k * bench.D + bench.CENTER + bench.LEVELS[j] - bench.LEVELS[k]
        assert np.allclose(pulse[dst, j * bench.D + bench.CENTER], u[k, j])


def test_real_many_copy_inputs_and_rotations_have_zero_native_angular_energy():
    rng = np.random.default_rng(53)
    spin = 1j * law.hat([1 / 3, 2 / 3, 2 / 3])
    for n in (1, 2, 3):
        dim = 3**n
        h = sum(
            np.kron(np.eye(3**i), np.kron(spin, np.eye(3 ** (n - 1 - i))))
            for i in range(n)
        )
        rho = rng.normal(size=(dim, dim))
        rho = rho @ rho.T
        rho /= np.trace(rho)
        v, _ = np.linalg.qr(rng.normal(size=(dim, dim)))
        assert (
            abs(np.trace(h @ rho)) < 1e-13 and abs(np.trace(h @ v @ rho @ v.T)) < 1e-13
        )
    assert len(DATA["native_menu_tomography"]) == 2
    assert all(
        row["rank_lower"] == 34
        for lab in DATA["native_menu_tomography"]
        for row in lab.values()
    )
