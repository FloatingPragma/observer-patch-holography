"""Verify the compact transfer packet against earlier owner forecasts and readings."""

from hashlib import sha256
import json
from math import log

import numpy as np
import pytest
from scipy.linalg import expm

from ...chime import memory, ports
from ...unison_spindle.law import G
from ...unison_weave import law as weave
from ..compass import archive
from ..last_clock import score
from . import retime_transfer as transfer

HERE = transfer.HERE
SAVED = json.loads((HERE / "retime_transfer.json").read_bytes())
FIT = json.loads((HERE / "retime.json").read_bytes())


def test_report_and_missing_sites():
    assert SAVED["windows"] == sha256(transfer.WINDOWS.read_bytes()).hexdigest()
    got = json.loads(json.dumps(transfer.report()))
    assert got["witness"] == SAVED["witness"] == FIT["opening_sha256"]
    assert got["windows"] == SAVED["windows"]
    assert got["at_B"] == SAVED["at_B"] == {"n": 0}
    runs = got["runs"]
    assert [r["active"] for r in runs.values()] == [622, 75, 1400]
    assert [r["all_eligible"]["n"] for r in runs.values()] == [230, 0, 71]
    for key, run in runs.items():
        expected = SAVED["runs"][key]
        assert run.pop("all_eligible") == pytest.approx(
            expected["all_eligible"], abs=1e-8, rel=0
        )
        assert run == {k: expected[k] for k in run}
        assert run["at_B"] == {"n": 0}
        assert [h for h, _ in run["reset_at_B"]] == [1033, 1038]
        assert run["active"] < 161 or min(u for h, u in run["reset_at_B"]) >= 131
    assert got["all_eligible"] == pytest.approx(SAVED["all_eligible"], abs=1e-8, rel=0)


def check_prefix(key, homes, reset, port, angle):
    """Independently identify seam, colour and orientation in the 22-write delivery."""
    info, tape = archive.inputs(key)
    edges, _, slots, _ = memory.chart(info)
    colours = weave.colours(3)
    code = weave.FACE[np.bitwise_xor.reduce(colours[edges], axis=1) - 1]
    offset = 0
    for t in range(22):
        for h in homes[reset <= t]:
            for j, peer in enumerate(tape["lab"][t, h]):
                (e,) = np.intersect1d(slots[h], slots[peer])
                assert port[offset, j] == code[e]
                z = (tape["lo"][t, e] - tape["hi"][t, e]) / np.sqrt(12)
                assert angle[offset, j] == pytest.approx(
                    z if peer > h else -z, abs=1e-13, rel=0
                )
            offset += 1
    assert offset == np.maximum(22 - reset, 0).sum() > 0


def backward(homes, reset, end, seal, port, angle):
    """Undo the private seal and then each pulse. Last column omits delivery."""
    ordinary = expm(1j * np.pi / 6 * G)
    free = {
        t: expm(1j * np.pi / 6 * (1 + x / FIT["denominator"]) * G)
        for t, x in enumerate(FIT["center_numerators"], start=131)
    }
    v = np.repeat(weave.TEST[homes % 2, :, None], 3, axis=2)
    for lag in np.unique(seal - end):
        group = seal - end == lag
        v[group, :, :2] = np.linalg.matrix_power(ordinary, int(lag)) @ v[group, :, :2]
    offset = len(angle)
    h2 = ports.H @ ports.H
    for t in range(end, 0, -1):
        live = reset < t
        u = v[live]
        first = offset - len(u)
        for j in (2, 1, 0):
            pos = port[first:offset, j]
            z = angle[first:offset, j, None, None]
            gate = np.eye(5) - 1j * np.sin(z) * ports.H[pos] + (np.cos(z) - 1) * h2[pos]
            u = gate @ u
        offset = first
        v[live] = ordinary @ u
        if t in free:
            v[live, :, 1] = u[:, :, 1] @ free[t].T
    assert offset == 0
    return abs(weave.PLUS @ v) ** 2


def test_terminal_forecasts_and_direction():
    outcomes = json.loads(score.SIGNS.read_bytes())["signs"]
    logs, bounded = [], []
    with np.load(transfer.WINDOWS) as packet:
        for key, f in score.read():
            end = int(f["stop"])
            ok = (f["reset"] <= 130) & (end >= 161)
            assert np.array_equal(transfer.select(f), ok)
            if not ok.any():
                assert key == "L3-1573002" and not any(
                    k.startswith(key) for k in packet
                )
                continue
            homes, reset = f["homes"][ok], f["reset"][ok]
            port, angle = packet[key + "-port"], packet[key + "-angle"]
            assert port.shape == angle.shape == (int((end - reset).sum()), 3)
            assert np.all(np.sort(port, axis=1) == [0, 1, 5])
            check_prefix(key, homes, reset, port, angle)
            p = backward(homes, reset, end, f["seal"][ok], port, angle)
            np.testing.assert_allclose(p[:, 0], f["prob"][ok, 0], atol=1e-10, rtol=0)
            np.testing.assert_allclose(p[:, 2], f["skip"][ok], atol=1e-10, rtol=0)
            predicted = transfer.probabilities(f, packet, key)
            np.testing.assert_allclose(p[:, :2], predicted, atol=1e-10, rtol=0)
            signs = np.array([outcomes[key][str(h)] for h in homes])
            a, b = np.where(signs[:, None] > 0, p[:, :2], 1 - p[:, :2]).T
            logs.append(np.log(a).sum() - np.log(b).sum())
            bounded.append(
                np.log(a - 1e-8).sum() - np.log(np.minimum(1, b + 3.1e-7)).sum()
            )
            row = SAVED["runs"][key]["all_eligible"]
            assert logs[-1] == pytest.approx(row["log_lr"], abs=1e-8, rel=0)
            assert bounded[-1] == pytest.approx(row["lower_log_lr"], abs=1e-8, rel=0)
    assert logs[0] > log(1000) and -log(1000) < logs[1] < 0
    assert sum(bounded) > log(1000)
    assert sum(bounded) == pytest.approx(
        SAVED["all_eligible"]["lower_log_lr"], abs=1e-8, rel=0
    )


def test_forecast_rejects_an_extra_pulse_row():
    key, f = next(score.read())
    with np.load(transfer.WINDOWS) as packet:
        altered = {
            name: np.concatenate((packet[name], packet[name][-1:]))
            for name in packet
            if name.startswith(key)
        }
    with pytest.raises(ValueError, match="suffix"):
        transfer.probabilities(f, altered, key)
