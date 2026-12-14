import json

import numpy as np

from . import outer_ceiling as m
from .history_check import compare


def test_measured_limits():
    data = m.read()
    compare(data, json.loads(m.OUT.read_bytes()), ("contrast", "mixture"))
    r = data["readings"]
    assert r["reference"]["contrast"][:7] == r["matched"]["contrast"][:7]
    assert r["reference"]["contrast"][7] - r["matched"]["contrast"][7] > 50000
    assert r["matched"]["gain_interval"][0] > 122000
    assert (
        r["minus"]["contrast"][3]
        < r["reference"]["contrast"][3]
        < r["weak"]["contrast"][3]
    )
    assert float(m.F(data["conditional_limits"]["proper_energy_R"])) > 0.00036526
    assert (
        float(m.F(data["conditional_limits"]["active_mass_R_if_interior_floor"]))
        > 0.00143919
    )


def test_stored_mixture_by_independent_launch():
    data = json.loads(m.OUT.read_bytes())
    records = data["readings"]
    states, gates = m.history_control.distributions()
    inputs, _ = m.nc.h.h.family.inputs()
    weights = np.array(data["mixture"]) / data["contrast_unit"]
    choices = [inputs["uniform"], inputs["second_harmonic"], states[0]]
    mix = sum(w * r for w, r in zip(weights, choices, strict=True))
    eig = np.linalg.eigvalsh(mix)
    p = eig[eig > 1e-12]
    assert (
        abs(-p @ np.log(p) - records["matched"]["entropy"]["entropy"] / m.nc.UNIT)
        < 1e-8
    )
    for i in (0, 4):
        # Propagate each actual arm in a different basis, starting at release.
        # For i=4 the first visit omits the sender, so the signal shifts by one.
        rest = (
            mix.reshape(3, 81, 3, 81).trace(axis1=0, axis2=2)
            if i == 0
            else mix.reshape(81, 3, 81, 3).trace(axis1=1, axis2=3)
        )
        v = np.array([1, 1j, 0]) / np.sqrt(2)
        ray = np.outer(v, v.conj())
        effect = np.kron(np.eye(81), ray) if i == 0 else np.kron(ray, np.eye(81))
        readings = []
        for launch in [ray, np.eye(3) / 3]:
            rho = np.kron(launch, rest) if i == 0 else np.kron(rest, launch)
            series = []
            for n in range(8 + int(i > 0)):
                op = gates[n % 2]
                rho = op @ rho @ op.conj().T
                series.append(np.vdot(effect, rho).real)
            readings.append(np.array(series[int(i > 0) :]))
        tagged, blank = readings
        assert max(abs(blank - 1 / 3)) < 1e-12
        expected = np.array(records["matched"]["contrast"]) / data["contrast_unit"]
        assert max(abs(1.5 * (tagged - blank) - expected)) < 1e-9
