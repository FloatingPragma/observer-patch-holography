"""Five marker positions, two dark probes and a phase comparison across the ends."""

from hashlib import sha256
from itertools import combinations
import json
from math import log
from pathlib import Path

import numpy as np

from . import contact_tensor as t
from . import shell_signs as ss

OUT = Path(__file__).with_suffix(".json")
POSITIONS = 3 ** np.arange(4, -1, -1)
E = np.eye(5, dtype=complex)
pack = t.pack


def marker(layers):
    return tuple(g[np.ix_(POSITIONS, POSITIONS)] for g in layers)


def stationary(a):
    j = a[::-1]
    z = j @ j @ j
    d = (z - z.conj().T) / (2j) - np.ones((5, 5)) / 10
    return ((E + d) / 5, (E - d) / 5)


def probes():
    for j, q in enumerate(E):
        yield str(j), q
    for i, j in combinations(range(5), 2):
        for label, phase in (("r", 1), ("i", 1j)):
            yield f"{i}{label}{j}", (E[i] + phase * E[j]) / np.sqrt(2)


def moments(odd):
    # Recover E,S,F in the three balls using the same directional settings.
    e, forward, back = [
        np.arange(1, 4) * (t.sb.tickets(v) @ odd) for v in (0, 0.6, -0.6)
    ]
    s = (16 * ((forward + back) / 2) - 25 * e) / 9
    flux = 4 * (back - forward) / 15
    return np.array([e - s, e + s + 2 * flux, e + s - 2 * flux])


def read():
    ref, _, layers, _ = t.j.prepare()
    a, b = marker(layers)
    ops = t.c.effects(), t.pulses(), t.survey.meter()
    base, remote = t.reports(ref, layers, ops)
    embed = np.eye(243)[:, POSITIONS]

    def receiver(rho):
        local, reports = t.reports(embed @ rho @ embed.T, layers, ops)
        hit = np.array([r[:, 0].mean() for r in reports])
        odd = 4 * (hit - 5 / 12) * np.array([-1, -1, 1, -1, 1, -1, -1, 1])
        assert np.max(abs(4 * t.combine(local, base) / log(2) - (odd - 1 / 3))) < 1e-12
        assert (
            np.max(abs(4 * t.combine(reports, remote) / log(2) + (odd - 1 / 3))) < 1e-12
        )
        return hit, moments(odd)

    rows = {}
    for label, z in probes():
        rows[label] = pack(receiver(np.outer(z, z.conj()))[0])
    blank = np.eye(243)[:, 0]
    _, empty = t.reports(np.outer(blank, blank), layers, ops)
    stationary_readings = {}
    for name, rho in zip(("plus", "minus"), stationary(a), strict=True):
        hits, val = receiver(rho)
        nhits, nval = receiver((a @ rho @ a.conj().T)[::-1, ::-1])
        assert np.max(abs(nhits - hits)) < 1e-12
        assert np.max(abs(b @ a @ rho @ a.conj().T @ b.conj().T - rho)) < 1e-12
        stationary_readings[name] = dict(
            hit=pack(hits), moments=pack(val), mirror=pack(nval[[0, 2, 1]])
        )
    tests = {}
    for label, z in (("sharp", E[0]), ("inverse", a.conj().T @ E[0])):
        hit, val = receiver(np.outer(z, z.conj()))
        tests[label] = dict(hit=pack(hit), moments=pack(val))
    for label, phase in (("quarter", 1j), ("half", -1)):
        arms = []
        for sign in (1, -1):
            z = (E[0] + sign * phase * E[4]) / np.sqrt(2)
            hit, val = receiver(np.outer(z, z.conj()))
            click = []
            for turn in (a, b, a):
                z = turn @ z
                click.append(abs(z[2]) ** 2)
            arms.append(dict(hit=pack(hit), moments=pack(val), centre=pack(click)))
        tests[label] = arms
    source = json.loads(ss.OUT.read_bytes())
    return dict(
        chart=source["chart"],
        shell_sha256=sha256(ss.OUT.read_bytes()).hexdigest(),
        unit=t.sb.UNIT,
        calibration=rows,
        blank=pack([r[:, 0].mean() for r in empty]),
        stationary=stationary_readings,
        controls=tests,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
