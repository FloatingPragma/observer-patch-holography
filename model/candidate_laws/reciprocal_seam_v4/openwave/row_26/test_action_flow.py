"""Local records, an actual second visit and an independent sender test."""

import json
from math import log

import numpy as np
from scipy.linalg import expm

from . import action_flow as f


def same(a, b, atol=3e-13):
    np.testing.assert_allclose(a, b, atol=atol, rtol=0)


def test_receipt_and_held():
    data = json.loads(f.OUT.read_bytes())
    replay = f.report()
    assert data.keys() == replay.keys()
    for key in data.keys() - {"records"}:
        assert data[key] == replay[key]
    for label, p in [("1/6", 1 / 6), ("1/3", 1 / 3), ("1/2", 1 / 2)]:
        actual = data["records"][label]
        for row, trial in zip(actual, replay["records"][label], strict=True):
            for name, value in trial.items():
                same(row[name], value)
            same(row["measured_match"], row["predicted_match"])
            same(row["dh_minus_dg_at_two"], 2 * row["predicted_odd_derivative"])
            same(row["dh_odd_at_one"], row["gh_odd_at_one"])
            same(
                row["dh_odd_at_two"] - row["dg_odd_at_two"],
                row["visibility"] * (1 / 3 - p),
            )
        # Independent native calculation sends each of twelve port rays,
        # retains a fourth site and traces the unused colours at the end.
        rays = f.c.COLOUR
        remote = f.c.channel(f.c.invariant(p), "D", "H", rays)
        same(np.einsum("aij,aji->a", remote, rays), actual[0]["predicted_match"])


def test_native_generator_and_all_pairs():
    pdg = (f.UNIT - f.DG) / 2
    gh = expm(-0.5j * np.pi * f.ODD)
    hook = 1j * (pdg @ f.ODD - f.ODD @ pdg)
    same(gh.conj().T @ (f.DG - f.DH) @ gh / 2, 2 * hook)
    for p in (1 / 6, 1 / 3, 1 / 2):
        launch = np.kron(f.c.MIXED, f.c.invariant(p))
        mix = (launch + f.DG @ launch @ f.DG) / 2
        for v in (1, -1):
            native = expm(-0.5j * np.pi * v * pdg)
            occupied = native @ launch @ native.conj().T
            same(occupied, f.pass_dg(p, v))
            for index in range(3):
                diff = (occupied - mix).reshape((3,) * 6)
                same(diff.trace(axis1=index, axis2=index + 3), 0)

            def read(angle):
                turn = expm(-1j * angle * pdg)
                return f.mean(f.ODD, turn @ occupied @ turn.conj().T)

            # The only gap of pdg is one. Opposite quarter turns yield
            # the exact derivative for an added odd-sector phase.
            derivative = (read(np.pi / 2) - read(-np.pi / 2)) / 2
            same(derivative, f.mean(hook, occupied))
            same(derivative, f.trial(p, v)["predicted_odd_derivative"])
            # Pair-only control on the same copies.
            same(f.mean(hook, mix), 0)
            same(f.mean(f.ODD, occupied), f.mean(f.ODD, mix))


def test_complete_register():
    # Keep even the nineteen outcomes with a zero sign.
    for p in (0, 1 / 6, 1 / 3, 1 / 2):
        blank = f.trial(p, 0)
        for v in (-1, -0.4, 0, 0.7, 1):
            row = f.trial(p, v)
            s = v * (1 - 3 * p) / 18
            w = (3 - p) / 9
            same(row["nonzero"], w)
            same(row["sign"], s)
            same(np.array(row["xyz"]) - blank["xyz"], f.SCORE * s / 8)
            same(np.sum(row["xyz"]), 1)
            same(row["measured_match"], 0.5 - 1.5 * s)
            # Tracing H without learning a result leaves exactly one
            # invariant parameter for the untagged subsequent release.
            pair = (
                f.pass_gh(f.pass_dg(p, v)).reshape((9, 3, 9, 3)).trace(axis1=1, axis2=3)
            )
            z = (p - 1 / 3) * (1 + 2 * v)
            same(z, p - 1 / 3 - 12 * s)
            same(pair, f.c.invariant(1 / 3 + z / 4))
            a = (1 + s / w) / 2
            deficit = w * (log(2) + a * log(a) + (1 - a) * log(1 - a))
            same(blank["entropy"] - row["entropy"], deficit)
            assert deficit >= s**2 / (2 * w) - 1e-14


def test_saturation_and_open_control():
    gamma = 1j * (f.DG @ f.GH - f.GH @ f.DG)
    same(f.mean(gamma, gamma), 48)
    for op in (f.UNIT, f.DG, f.GH, f.DH):
        same(f.mean(gamma, op), 0)
    for p in (1 / 6, 1 / 3, 1 / 2):
        launch = np.kron(f.c.MIXED, f.c.invariant(p))
        centre = f.pass_dg(p, 0)
        s = (1 / 3 + p) / 2
        for trial in (f.pass_dg(p, 1), f.pass_dg(p, -1), centre, launch):
            e = f.mean(f.UNIT - (f.GH + f.DH) / 2, trial) - 2 * s
            delta = f.mean((f.DG - f.DH) / 2, f.pass_gh(trial))
            rest = trial - centre - delta * gamma / 24
            same(
                f.mean(rest, rest) + delta**2 / 12,
                f.mean(trial, trial) - f.mean(centre, centre) + (1 - 3 * p) * e / 18,
            )
            same(f.mean(launch, launch) - f.mean(centre, centre), (1 / 3 - p) ** 2 / 12)
        # A changed angle generally splits the two input odd rates.
        turned = expm(0.3j * f.DG)
        alt = turned @ launch @ turned.conj().T
        same(f.mean((f.GH - f.DH) / 2, alt), (1 / 3 - p) * np.cos(0.6))
    # Replacing the triple from elsewhere is outside the purity hypothesis.
    reset = f.UNIT / 27 + gamma / 64
    assert np.linalg.eigvalsh(reset).min() > 0
    same(f.mean(f.UNIT, reset), 1)
    for edge in (f.DG, f.GH, f.DH):
        same(f.mean((f.UNIT - edge) / 2, reset), 1 / 3)
    same(f.mean((f.DG - f.DH) / 2, f.pass_gh(reset)), 3 / 8)
