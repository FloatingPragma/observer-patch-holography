"""Two conditional rates for additive material prices. No clock or work source is inferred."""

import argparse
from fractions import Fraction as F
from itertools import permutations
import json
from math import acos, asin, pi
from pathlib import Path
import numpy as np

from .....coupled.electric_audit import (
    held_pointers,
    operator_state_tables,
    probe_blades,
)
from . import measure as m
from ...light_balance.support import measure as support

OUT = Path(__file__).with_name("reference.json")


def neutral_test(cases, charts, trials):
    # Balanced currents alone confer no ability to mix loads.
    chart = json.loads(support.OUT.read_bytes())["charts"][0]
    entries = chart["links"]
    e = [F(v) for _, _, v in entries]
    blank = list(map(F, chart["blank_links"]))
    change = [a - b for a, b in zip(e, blank, strict=True)]
    delta = {
        x: sum(
            z * (int(i == x) - int(j == x))
            for (i, j, _), z in zip(entries, change, strict=True)
        )
        for x in {u for i, j, _ in entries for u in (i, j)}
    }
    assert {x: q for x, q in delta.items() if q} == {
        support.A: -3,
        support.X: 1,
        support.Y: 1,
        support.Z: 1,
    }
    price = sum(a * a - b * b for a, b in zip(e, blank, strict=True)) / 36
    assert price == F(5, 36) and sum(z * z for z in change) / 36 == price
    # The alternating colour tensor transforms by det(C), D by det(W).
    ops = np.concatenate((np.array(charts), trials))
    assert (
        max(abs(ops[:, :3, 3:]).flat) < 1e-12 and max(abs(ops[:, 3:, :3]).flat) < 1e-12
    )
    np.testing.assert_allclose(
        np.linalg.det(ops[:, :3, :3]) * np.linalg.det(ops[:, 3:, 3:]),
        1,
        atol=1e-12,
        rtol=0,
    )
    for abc in permutations((1, 2, 3)):
        assert sum(m.native.N[k] for k in (6, *abc)) == 5
        assert sum(m.native.Q[k] for k in (6, *abc)) == 0
    control = {}
    for name in ("first", "shifted"):
        c, w, d = cases[name]["plates"]
        delta_rate, chi = cases[name]["decoded"]
        phi = 3 * c + d + float(price) / 3
        # Ideal extra quadratures on the blank--group subspace.
        psi = np.array([1, np.exp(-1j * phi)]) / np.sqrt(2)
        x, y = [
            abs(np.vdot(np.array([1, axis]) / np.sqrt(2), psi)) ** 2
            for axis in (1, -1j)
        ]
        total = np.angle(complex(2 * x - 1, 2 * y - 1)) - float(price) / 3
        recovered = (total + 3 * delta_rate + chi) / 5
        assert abs(recovered - w) < 1e-12
        control[name] = dict(
            plus=[round(float(x), 12), round(float(y), 12)],
            recovered=round(float(recovered), 12),
        )
    return dict(
        field=str(price),
        contact_group=[support.A, support.Y, support.Z, support.X],
        extra_effect="unregistered coherent group versus blank",
        controls=control,
    )


def run(collider=None):
    data, _, echo, receiver, pulses = m.apparatus(collider)
    charts, trials = operator_state_tables()
    axes = list(probe_blades())
    assert axes[2][0] == "22-33"
    blades = np.array([np.array(b.evalf(), complex) for _, b in axes])
    chart = charts[30]
    idle = chart.conj().T @ trials[0] @ chart
    np.testing.assert_allclose(idle, np.eye(5), atol=1e-13)
    cases = {}
    for name, (c, w, d), fixed in [
        ("no_plate", (0, 0, 0), True),
        ("weak_only", (0, 1 / 16, 0), True),
        ("first", (1 / 32, 3 / 32, 5 / 32), True),
        ("shifted", (5 / 32, 7 / 32, 13 / 32), True),
        ("moving_reference", (1 / 32, 3 / 32, 5 / 32), False),
    ]:
        rows = []
        for n in (0, 1, 2):
            plate = np.diag(np.exp(-1j * n * np.array([c] * 3 + [w] * 2)))
            held = idle @ plate
            if not fixed:
                held = held @ plate.conj().T
            plus = held_pointers(held[None, :, :], blades)[0, 2]
            h = [m.score(m.counts(echo, receiver, p, n * (2 * w - d))) for p in pulses]
            rows.append([round(float(x), 14) for x in (plus, *h)])
        delta = asin(5 * (rows[1][0] - 0.5))
        chi = acos(2 * rows[1][1]) - pi / 6
        assert (
            abs(delta - ((w - c) if fixed else 0)) < 1e-11
            and abs(chi - (2 * w - d)) < 1e-11
        )
        prediction = [
            0.5 + np.sin(2 * delta) / 5,
            *[0.5 * np.cos(2 * chi + s * pi / 6) for s in (1, -1)],
        ]
        np.testing.assert_allclose(prediction, rows[2], atol=1e-12, rtol=0)
        cases[name] = dict(
            plates=[c, w, d],
            fixed=fixed,
            rates=rows,
            decoded=[round(delta, 10), round(chi, 10)],
        )
    assert cases["first"]["rates"] == cases["shifted"]["rates"]
    # Paired detector with compensating charge. The conjugate input phase lives
    # on the reference. Each retained flux then has just one extra phase.
    q = np.array(m.native.Q[1:6])
    turn = np.exp(-1j * pi / 2 * (1 + 2 * q / 3))
    error = 0
    count = 0
    for chart in charts:
        raw = trials @ chart
        for ops in (raw, chart.conj().T @ raw):
            shifted = turn[:, None] * ops * turn.conj()[None, :]
            diff = held_pointers(shifted, blades) - held_pointers(ops, blades)
            error = max(error, np.max(abs(diff)))
            count += diff.size
    assert error < 1e-12 and count == 904320
    uncompensated = held_pointers((idle * turn)[None, :, :], blades)[0, :4]
    return {
        **{k: data[k] for k in ("release", "run", "lead", "manifest_sha256")},
        "scope": "Planted phases on supplied copies. No observed material duration or absolute price.",
        "order": ["held_22-33", "positive_split", "negative_split"],
        "cases": cases,
        "compensated_settings": count,
        "absolute_difference_below": 1e-12,
        "code_only_plus": np.round(uncompensated, 12).tolist(),
        "neutral_sensitivity": neutral_test(cases, charts, trials),
        "weak_price": None,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
