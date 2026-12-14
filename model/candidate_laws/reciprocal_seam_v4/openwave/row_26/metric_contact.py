"""Directional stress at 481 against arbitrary positive changes of contact duration."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import contact_tensor as t
from . import low_inner as low
from . import stationary_pair

OUT = Path(__file__).with_suffix(".json")
SITE = 3 ** np.arange(4, -1, -1)
SLOTS = [3, 4, 2]  # pulse on 483, tags from 291 and from 483
DIRECTIONS = np.array([[1, 4, 1 / 4], [1, 1, 1], [1, 1 / 4, 4]])
pack = t.pack


def preparations(layers):
    """Same five stocks on every arm. The first marker coordinate fixes the phase."""
    a, b = (gate[np.ix_(SITE, SITE)] for gate in layers)
    w, v = np.linalg.eig(b @ a)
    u, h, k = (v[:, j] for j in np.argsort(w.real)[[4, 0, 2]])
    u, h, k = (np.eye(243)[:, SITE] @ (z * abs(z[0]) / z[0]) for z in (u, h, k))
    z = (-12 + 5j) / 13

    def pure(x):
        return np.outer(x, x.conj())

    return {
        "h": pure(h),
        "k": pure(k),
        "stationary": (2 * pure(h) + 3 * pure(k)) / 5,
        "moving": pure((h + z * k + np.sqrt(2) * u) / 2),
        "erased": (pure(h) + pure(k) + 2 * pure(u)) / 4,
    }


def matched():
    data = json.loads(low.OUT.read_bytes())
    vec = low.fb.base.read()["witness"][data["line"]]["v"]
    line = np.zeros(243, complex)
    line[sorted(j + k for j in SITE for k in SITE if j > k)] = np.array(vec) @ [1, 1j]
    p = data["weight"] / data["unit"]
    rho = p * np.outer(line, line.conj()) / np.vdot(line, line).real
    rho[0, 0] = 1 - p
    return {"low": rho, "high": stationary_pair.launch()[0]}


def read():
    ref, _, layers, _ = t.j.prepare()
    ops = t.c.effects(), t.pulses(), t.survey.meter()
    base, _ = t.reports(ref, layers, ops)
    rows = {}
    odd = {}
    for key, rho in (preparations(layers) | matched()).items():
        local, remote = t.reports(rho, layers, ops)
        hits = np.array([remote[i][:, 0].mean() for i in SLOTS])
        slots = 4 * (hits - 5 / 12) * np.array([-1, 1, 1])
        # Independent receiver check on the complete local tables.
        assert (
            np.max(abs(t.combine(local, base)[SLOTS] - np.log(2) * (slots - 1 / 3) / 4))
            < 1e-12
        )
        energy, flux, press = (
            slots.sum(),
            slots[2] - slots[1],
            slots.sum() - 2 * slots[0],
        )
        rep = []
        for j, gate in enumerate(layers * 2):
            op = t.sb.r.f.st.src.repeat_effect(False)
            part = t.sb.r.f.st.src.o.region
            rep.append(
                [
                    np.vdot(op, part(rho, i, 2)).real
                    for i in ((0, 2) if j % 2 == 0 else (3, 1))
                ]
            )
            rho = gate @ rho @ gate.conj().T
        odd[key] = 3 - 4 * np.array(rep)
        o, i = odd[key].T
        q = -o[0] + i[0] + i[1] + 2 * o[2]
        qp = -o[1] + i[1] + i[2] + 2 * o[3]
        signed = np.array([(q + qp) / 2, (qp - q) / 2, (q + qp) / 2 - 2 * i[0]])
        assert np.max(abs(signed - [energy, flux, press])) < 1e-12
        rows[key] = dict(
            repeat=pack(rep),
            hit=pack(hits),
            dxy=pack(slots),
            EFS=pack([energy, flux, press]),
            directional=pack(DIRECTIONS @ slots),
        )
    upper = (np.sqrt(odd["h"][:2]) + np.sqrt(odd["k"][:2])) ** 2 / 4
    margin = odd["stationary"][:2] - upper
    assert np.min(margin) > 0.00133
    return dict(
        clock_sha256=sha256(t.j.OUT.read_bytes()).hexdigest(),
        low_sha256=sha256(low.OUT.read_bytes()).hexdigest(),
        chart=json.loads(t.j.OUT.read_bytes())["chart"],
        unit=t.sb.UNIT,
        cases=rows,
        odd_upper_moving=pack(upper),
        guaranteed_difference=pack(margin),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
