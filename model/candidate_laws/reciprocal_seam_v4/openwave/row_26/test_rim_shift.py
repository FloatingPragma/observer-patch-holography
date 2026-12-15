"""Verify the neutral receiver, two independent copies and the later focus."""

import json

import numpy as np
from . import rim_shift as r
from . import rim_refocus as f


def test_frozen_program_and_causal_front():
    data = json.loads(r.OUT.read_text())
    assert np.max(abs(r.program() - np.array(data["launches"]))) <= 1
    for cut, stop in ((1, 11), (6, 11), (1, 12)):
        raw = r.counts(cut, stop)
        launch = r.launches()
        through = (launch @ r.m.neutral(1, cut)[:, r.m.INDEX].T) * r.m.neutral(
            cut, stop
        )[2, :]
        signs = np.einsum("abij,ij->ba", raw, r.operator())
        amp = through.sum(1)
        np.testing.assert_allclose(signs[:, 0], abs(amp) ** 2, atol=1e-14)
        np.testing.assert_allclose(
            signs[:, 1:6],
            abs(amp)[:, None] ** 2
            - 2 * (amp[:, None].conj() * through[:, r.m.INDEX]).real,
            atol=1e-14,
        )
        a = r.result(raw, 1 / 6)
        b = r.result(raw, 1 / 2)
        if stop == 11:
            assert max(abs(np.array(r.result(raw, None)["self_squares"]))) < 3e-12
            np.testing.assert_allclose(a["signs"], b["signs"], atol=1e-14)
            assert min(a["self_squares"]) > 0.07
        else:
            assert np.max(abs(np.array(a["signs"]) - b["signs"])) > 0.014
        entry = next(
            q for q in data["cases"] if (q["phase_cut"], q["reception"]) == (cut, stop)
        )
        for x in entry["cases"]:
            actual = r.result(raw, x["odd"])
            for label in ("signs", "self_squares", "centroid_volume", "centroid_area"):
                np.testing.assert_allclose(
                    actual[label], x[label], rtol=2e-8, atol=1e-10
                )


def test_later_launch_directly_and_frozen_dial():
    # Propagate the complete superposition, including the untouched reference,
    # separately from the complex transfer inversion.
    data = json.loads(f.OUT.read_text())
    values = f.report()
    for key, ref in data["programs"].items():
        run = values["programs"][key]
        assert np.max(abs(np.array(run["launches"]) - ref["launches"])) <= 1
        launch = f.decoded(np.array(ref["launches"]))
        array = f.arms()
        for i in (0, 2, 4):
            phase = np.ones(5)
            phase[i] = -1
            initial = (
                array[:, 5:6] + np.einsum("xki,jk->xji", array[:, :5], launch * phase)
            ) / np.sqrt(2)
            measurement = r.read(r.step(initial, 1, 12))
            for row in ref["settings"]:
                signs = np.einsum("ijk,jk->i", measurement, r.operator(row["odd"]))
                np.testing.assert_allclose(
                    signs, np.array(row["flip"])[:, i], atol=5e-14
                )
        assert run["identity_error"] < 1e-12
        assert max(abs(np.array(run["settings"][1]["self_squares"]))) < 3e-12
        for row in run["settings"]:
            assert min(row["idle"]) > 0.05
        if key == "in_phase":
            assert min(run["end_to_end"]) > 0.034
            assert max(run["settings"][0]["self_squares"]) > 0.093
            assert min(run["settings"][2]["self_squares"]) < -0.096
        else:
            assert max(run["end_to_end"]) < 2e-12
            assert (
                max(abs(v) for a in run["settings"] for v in a["self_squares"]) < 3e-12
            )
            assert (
                min(
                    abs(
                        np.array(run["settings"][0]["idle"])
                        - run["settings"][2]["idle"]
                    )
                )
                > 0.0009
            )


def test_lottery_is_a_held_control():
    # Explicit six even and three odd GH basis directions independently.
    for p in f.DIALS:
        rho = np.zeros((9, 9))
        for i in range(3):
            for j in range(i, 3):
                e = np.eye(9)[3 * i + j]
                b = np.eye(9)[3 * j + i]
                if i == j:
                    rho += (1 - p) * np.outer(e, e) / 6
                else:
                    rho += (1 - p) * np.outer(e + b, e + b) / 12 + p * np.outer(
                        e - b, e - b
                    ) / 6
        np.testing.assert_allclose(rho, r.operator(p), atol=1e-16)
