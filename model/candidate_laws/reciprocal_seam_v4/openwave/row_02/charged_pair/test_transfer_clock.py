"""Audit the cross-level forecast with recorded visits and a separate swap circuit."""

import json
from itertools import product
from pathlib import Path

import numpy as np

from ....dynamics import Sector
from ....runner import check
from . import transfer_clock as m


def test_catalogue_record():
    data = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    check(m.read(), data)
    assert data["issuers"] == 164592
    assert sum(p["issuers"] for p in data["panels"].values()) == 2*164592
    assert len(data["panels"])*len(data["stops"])*len(data["columns"]) == 960
    assert max(data["radius"]) < .004
    assert min(p["sign_margin"] for p in data["panels"].values()) > .18
    assert data["gain"][0] < np.pi/4 < data["gain"][1]
    assert data["coefficient"][0] < 1/108 < data["coefficient"][1]
    assert data["electron_rest_energy"] is None


def test_independent_native_circuit():
    # Build each column from the two outgoing electric readings and measured
    # scale. Compare signed and incoherent histories at the calibration corners.
    calibrator = json.loads((m.ROOT / m.FILES[0]).read_bytes())
    panel, = [p for p in calibrator["panels"] if p["field"] == 0]
    gain, coeff = m.scale(panel["ends"]["receiver"]["matched"])
    native = json.loads((m.ROOT / m.FILES[1]).read_bytes())
    limits = np.array(json.loads(Path(m.__file__).with_suffix(".json").read_bytes())["radius"])
    for row in native["panels"].values():
        first = 1 if row["birth_first"] else -1
        a = 5 if row["charge_A"] == -3 else 4
        s = Sector(((0, 1), (0, 2))[::first], {0: a, 1: 9-a, 2: 0},
                   (row["write_AH"], row["gate_reference"])[::first])
        perm = s.swaps[s.edges.index((0, 2))]
        lower = (np.array(s.words) == 5).astype(float)
        loaded = np.array(s.words)[:, 2] != 0
        electric = np.sum(np.square(s.fluxes), axis=1)
        for g, c in product(m.end.bounds(gain), m.end.bounds(coeff)):
            def turn(order):
                j = np.arange(6)
                delta = (electric[order]-electric)*c/2
                w = np.hypot(g, delta)
                rot = np.exp(-1j*(g+delta+electric*c))
                u = np.zeros((6, 6), complex)
                u[j, j] = rot*(np.cos(w)+1j*delta*np.sin(w)/w)
                u[order, j] = rot*1j*g*np.sin(w)/w
                return u

            u, v = map(turn, s.swaps)
            for n, bank, tol in zip(m.STOPS, row["stops"], limits, strict=True):
                wave = np.linalg.matrix_power(v @ u, n//2)[:, 0]
                mixed = np.linalg.matrix_power(abs(v)**2 @ (abs(u)**2), n//2)[:, 0]
                if n % 2:
                    wave = u @ wave
                    mixed = abs(u)**2 @ mixed
                p = abs(wave)**2
                odd = (1-np.vdot(wave, wave[perm]).real)/2
                expected = [*(p @ lower), p @ loaded, odd, mixed @ lower[:, 2], mixed @ loaded, .5]
                assert max(abs(np.subtract(expected, bank))) < tol
