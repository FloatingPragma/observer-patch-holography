import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import projector
from model.candidate_laws.mamenas_visser.openwave.row_05 import instrument as detector
from model.candidate_laws.mamenas_visser.openwave.row_05.__main__ import HERE

DATA = json.loads((HERE / "results.json").read_bytes())


def test_enrollments_near_and_remote_return_all_original_launches():
    for lab in DATA["labs"]:
        assert len(lab["sources"]) == 4
        assert all(sum(bins) == detector.SHOTS for bins in lab["spinor_standard"])
        assert all(bins[-1] == 0 for bins in lab["spinor_standard"])
        for r in lab["sources"]:
            source, mid, far = r["path"]
            board = detector.cell().neighbours
            assert source != far and far not in board[source]
            assert mid in board[source] and far in board[mid]
            assert set(v["target"] for v in r["near"]) == set(board[source])
            assert len(r["near"]) == 30
            distributions = (
                [v["idle_activehit_activemiss_refused"] for v in r["near"]]
                + [b for arms in r["remote"].values() for b in arms.values()]
                + [b for d in r["spin"].values() for b in d]
            )
            assert all(sum(bins) == detector.SHOTS for bins in distributions)
            assert all(0 < bins[-1] < detector.SHOTS for bins in distributions[:-12])


def test_no_mirror_signal_on_real_probes_contact_sign_on_complex_ones():
    rng = np.random.default_rng(7)
    for _ in range(10):
        v = rng.normal(size=3) + 1j * rng.normal(size=3)
        h = rng.normal(size=3)
        v, h = v / np.linalg.norm(v), h / np.linalg.norm(h)
        p = detector.active_probability(projector(v), projector(h))
        pc = detector.active_probability(projector(v.conj()), projector(h))
        assert math.isclose(p, pc, abs_tol=1e-13)
        assert math.isclose(p, (1 - abs(np.vdot(v, h)) ** 2) / 2, abs_tol=1e-13)
        assert math.isclose(
            detector.active_probability(projector(v), np.eye(3) / 3),
            1 / 3,
            abs_tol=1e-13,
        )
    for lab in DATA["labs"]:
        for r in lab["sources"]:
            rates = {}
            for record in r["near"]:
                idle, hit, missed, refused = record["idle_activehit_activemiss_refused"]
                rates[record["target"], record["source"], record["probe"]] = (
                    detector.bounds(missed, idle + hit + missed)
                )
            for target in detector.cell().neighbours[r["port"]]:
                lo, hi = detector.diff(
                    rates[target, "positive", "real"], rates[target, "negative", "real"]
                )
                assert -0.0018 < lo < 0 < hi < 0.0018
                for same, opposite in zip(
                    detector.SIGNS, reversed(detector.SIGNS), strict=True
                ):
                    assert (
                        rates[target, same, opposite][0] > rates[target, same, same][1]
                    )
            for arm, expectation in (
                ("native", 0.0),
                ("driven", 2 * math.sin(math.pi / 12)),
            ):
                ds = detector.diff(
                    *(detector.remote_y(r["remote"][s][arm]) for s in detector.SIGNS)
                )
                assert ds[0] <= expectation <= ds[1]


def test_complete_internal_square_means_distinguish_integer_and_half_spin():
    from model.candidate_laws.mamenas_visser import candidate as law

    spin = [1j * law.hat(axis) for axis in np.eye(3)]
    assert np.array_equal(sum(h @ h for h in spin), 2 * np.eye(3))
    for lab in DATA["labs"]:
        for r in lab["sources"]:
            for arm, banks in r["spin"].items():
                lo, hi = detector.spin_summary(banks)
                assert 1.9964 < lo <= 2 <= hi < 2.0034
                if arm == "raw":
                    for positive, zero, negative, refused in banks:
                        a = detector.bounds(positive, positive + zero + negative)
                        b = detector.bounds(negative, positive + zero + negative)
                        assert a[0] <= b[1] and b[0] <= a[1]
        square = sum((p + m) / detector.SHOTS / 4 for p, m, _ in lab["spinor_standard"])
        assert square == 0.75


def test_two_full_turns_and_commutator_discriminate_scalar_control():
    wanted = {
        "turn_2pi": (1, -1, -1),
        "turn_4pi": (1, 1, 1),
        "perpendicular_commutator": (1, 1, -1),
    }
    for word, signs in wanted.items():
        out = DATA["spatial"]["summary"][word]
        for arm, sign in zip(
            ("canonical_vector", "scalar_phase", "geometric_spinor"), signs, strict=True
        ):
            lo, hi = out[arm]["X_envelope"]
            assert out[arm]["channels"] == 32 and (
                lo > 0.9945 if sign == 1 else hi < -0.9945
            )
            assert out[arm]["Y_envelope"][0] <= 0 <= out[arm]["Y_envelope"][1]
        lo, hi = out["dephased_paths"]["X_envelope"]
        assert -0.009 < lo <= 0 <= hi < 0.009
