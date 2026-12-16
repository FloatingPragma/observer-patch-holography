"""Compare the interval readers with independent native evolution."""

import json
import numpy as np
from scipy.linalg import expm
from . import probe_rank as rank
from .crossing_bit import launch_directions
from .probe_guide import registration, open_guide, effect


def test_inverses_with_outward_rounding():
    results = rank.receipt()
    saved = json.loads(rank.OUT.read_text())
    for k, records in results["guides"].items():
        for a, b in zip(records, saved["guides"][k], strict=True):
            assert a["receiver"] == b["receiver"]
            for name, cap in {
                "matched": 134,
                "short": 21374,
                "longer": 286,
                "predict_next": 10,
            }.items():
                assert a[name]["gain_upper"] == b[name]["gain_upper"] <= cap
                assert np.array_equal(a[name]["coefficients"], b[name]["coefficients"])


def test_replay_from_native_electric_generator():
    panel = json.loads(rank.OUT.read_bytes())
    directions = list(launch_directions().values())
    rng = np.random.default_rng(129345)
    z = rng.normal(size=(20, 20)) + 1j * rng.normal(size=(20, 20))
    q = rank.Q
    # Independent steady inputs, one pure and one with several eigenvalues.
    for k, sheet in registration().items():
        for case in panel["guides"][k]:
            s, _, x, labels = open_guide(sheet, [case["site"]], [1])
            gate = np.eye(len(x), dtype=complex)
            for leg in s.layers:
                gate = expm(-1j * s._generator(leg)) @ gate
            home = labels[:, -1] == 1
            series = []
            for _ in range(33):
                x = gate @ x
                series.append(effect(x, home))

            def predict(key, ops):
                return np.einsum("a,aij->ij", case[key]["coefficients"], ops)

            short = predict("short", [rank.ID, *series[1:20]])
            long = predict("longer", [rank.ID, *series[1:32]])
            forecast = predict("predict_next", [rank.ID, *series[1:32]])
            m = predict("matched", series[1:5])
            assert max(abs(np.vdot(u, m - q)) for u in directions) < 1e-10
            for launch in unprobed(z):
                for op in (short - q, long - q, forecast - series[-1]):
                    assert abs(np.vdot(launch, op)) < 1e-8
            # Leaving the steady family breaks the identification.
            assert np.linalg.norm(long - q) > 1


def unprobed(z):
    from ..row_23.neutral_balance import F

    _, u = np.linalg.eig(F)
    for v in (u[:, :1], u @ np.diag(np.diag(z))):
        rho = v @ v.conj().T
        rho = rho / rho.trace()
        assert np.max(abs(F @ rho - rho @ F)) < 1e-13
        yield rho
