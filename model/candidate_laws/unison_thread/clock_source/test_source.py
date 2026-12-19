"""Independent readings and controls. The archived hand outcomes stay unused."""

import json
from math import pi

import numpy as np
import pytest
from scipy.stats import chi2, poisson

from ...chime import ports, sphere
from ...unison_loom import reader
from ...unison_shuttle.cycles.paths import arrangements
from ...unison_spindle.law import G, RATIO
from ...unison_weave.law import TEST
from ..turnaround import forecast
from . import measure, read


def _second_field(info, tape):
    """Independent derivative of loops, Taylor exponential, and doublet trace."""
    mesh, _, _, u, _, x = arrangements(info, tape["lab"])
    angles = (tape["lo"][0] - tape["hi"][0]) * np.sqrt(reader.S) / 2
    links = reader.pulses(ports.H[mesh.port], angles)
    electric = np.zeros_like(links)
    series = []
    for gain in x - u:
        series.append(-electric[:, 3:, 3:].trace(axis1=1, axis2=2).imag)
        _, force = reader.loops_and_gradient(mesh, links)
        electric += gain[:, None, None] * reader.Y - reader.H * force
        links = links @ reader.drift(electric)
    return mesh.pair, np.stack(series)


def _differences(info, tape, rows, exposures):
    """Perturb physical gates on each reported path, including both timing bands."""
    n = len(info["faces"])
    words = sphere._codes(info).astype(int).reshape(n, -1, 3)
    load = words[:, :, -1] // 3 % 3 - words[:, :1, 0] // 27
    lap = 3 * np.eye(n)
    lap[np.arange(n)[:, None], info["neighbors"]] = -1
    potential = np.linalg.solve(lap + 1 / n, load)
    drift = np.zeros_like(potential)
    drift[:, 1:] = potential[:, :-1].cumsum(1) / 3
    h = 1e-6
    delta = np.vstack([np.zeros(7), h * np.eye(7), -h * np.eye(7)])
    slow = G[:3, :3]
    result = []
    for r, q, seq in zip(
        rows, exposures, forecast.transforms(info, tape, rows), strict=True
    ):
        v = np.tile(reader.RESET, (len(delta), 1))
        t = 0
        for name, gate, _ in seq:
            if name != "free":
                v = v @ gate.T
                continue
            s, d = 1 + delta[:, :2].T + q[t] * delta[:, 4:6].T
            if t + 1 in r["movement"]:
                s += delta[:, 2]
                d += delta[:, 3]
            v[:, :3] += np.expm1(-1j * pi / 6 * s[:, None]) * (v[:, :3] @ slow.T)
            v[:, 3:] *= np.exp(-1j * pi / 6 * RATIO * d[:, None])
            # The sum over all crossings within a write telescopes at the two ends.
            i, j = r["closes"][t : t + 2]
            phase = (drift[i, t] - drift[j, t]) * delta[:, 6]
            v *= np.exp(phase[:, None] * np.diag(reader.Y))
            t += 1
        p = abs(v @ TEST[r["j"] % 2].conj()) ** 2
        result.append((p[1:8] - p[8:]) / (2 * h * np.sqrt(p[0] * (1 - p[0]))))
    return np.stack(result)


@pytest.mark.parametrize(
    "name", ["L3-1563001"] + [f"L2-156200{i}" for i in range(1, 9)]
)
def test_local_exposure_and_tangents(name):
    info, tape, rows = read.delivery(name)
    assert set(tape) == {"lab", "lo", "hi"}
    ends, c = read.central(info, tape)
    pairs, ref = _second_field(info, tape)
    np.testing.assert_array_equal(pairs, ends)
    np.testing.assert_allclose(ref, c, atol=1e-9, rtol=0)
    q, counts = read.sampled(ends, c, rows)
    times = np.zeros_like(counts)
    for r, values in zip(rows, q, strict=True):
        assert len(values) == r["t"] and values[0] == 0
        for t, home in enumerate(r["closes"][:-1]):
            incident = (pairs == home).any(1)
            assert incident.sum() == 3
            times[t, incident] += 1
            assert values[t] == pytest.approx(
                np.sum(ref[t, incident] ** 2) / 24, abs=1e-10
            )
    np.testing.assert_array_equal(counts, times)
    assert counts.max() == 2
    with pytest.raises(ValueError, match="duplicate"):
        read.sampled(ends, c, rows + rows[:1])
    x = measure.design(info, tape, rows, q)
    np.testing.assert_allclose(_differences(info, tape, rows, q), x, atol=1e-6, rtol=0)
    # With a separate adjustable phase on each row even this tangent is spanned.
    assert np.min(abs(x[:, 5])) > 1e-5
    np.testing.assert_allclose(x[:, 5] * (x[:, 4] / x[:, 5]), x[:, 4], atol=1e-12)
    # Independently remove all six other score columns by a QR decomposition.
    basis = np.linalg.qr(np.delete(x, 4, axis=1))[0]
    tangent = x[:, 4] - basis @ (basis.T @ x[:, 4])
    expected = measure.sensitivity([x])["free"]["tangent_information_after_doublet"]
    assert tangent @ tangent == pytest.approx(expected, abs=1e-10) and expected > 0


def test_central_ambiguity_and_offsets():
    info, tape, rows = read.delivery("L2-1562001")
    ends, c = read.central(info, tape)
    q, counts = read.sampled(ends, c, rows)
    y = (tape["lo"] + tape["hi"]) / 2
    # Remove all meter averages while retaining the settings and path.
    z = (tape["lo"] - tape["hi"]) / 2
    balanced = dict(tape, lo=z, hi=-z)
    for a, b in zip(q, read.exposure(info, balanced, rows), strict=True):
        np.testing.assert_allclose(a, b, atol=1e-11)
    np.testing.assert_allclose(
        measure.design(info, tape, rows, q),
        measure.design(info, balanced, rows, q),
        atol=1e-11,
    )
    shifted = y + np.linspace(-20, 20, y.shape[1])
    for mode in (True, False):
        raw = measure.meter(c, y, counts, mode)
        offset = measure.meter(c, shifted, counts, mode)
        if mode:
            for k in (1, 2):
                np.testing.assert_allclose(raw[k], offset[k], atol=1e-10, rtol=0)
        else:
            assert offset[1][2] > 2 * raw[1][2]
    doublet = np.diag([0, 0, 0, 1, 1])
    for values, seq in zip(q, forecast.transforms(info, tape, rows), strict=True):
        v = np.column_stack([reader.RESET, reader.RESET])
        t = 0
        for name, gate, _ in seq:
            np.testing.assert_allclose(
                gate @ doublet, doublet @ gate, atol=1e-12, rtol=0
            )
            v = gate @ v
            if name == "free":
                lam = values[t]
                v[:, 0] *= np.exp(lam * np.diag(reader.Y))
                v[3:, 1] *= np.exp(-5j * lam / 6)
                t += 1
        np.testing.assert_allclose(
            v[:, 0], np.exp(1j * sum(values) / 3) * v[:, 1], atol=1e-11
        )


def test_report_and_lower_endpoints():
    saved = json.loads((read.HERE / "result.json").read_bytes())
    actual = measure.report()
    assert actual["plan"] == saved["plan"] and actual["view"] == saved["view"]
    assert actual["release_list"] == saved["release_list"]
    for level, n in (("L3", 127), ("L2", 217)):
        panel = actual["panels"][level]
        old = saved["panels"][level]
        assert panel["signs"] == n and panel["fisher"]["rank"] == 7
        for mode in ("fixed", "free"):
            for k, value in panel["fisher"][mode].items():
                np.testing.assert_allclose(value, old["fisher"][mode][k], atol=1e-9)
        for mode in ("absolute", "varying"):
            for k in ("predicted", "measured", "sd", "lower"):
                assert panel[mode][k] == pytest.approx(old[mode][k], abs=1e-8)
            for group in panel[mode]["groups"].values():
                # Independent Poisson mixture of central chi-square tails.
                v, df, lb = (group[k] for k in ("statistic", "df", "lower"))
                j = np.arange(int(lb + 200))
                tail = poisson.pmf(j, lb / 2) @ chi2.sf(v, df + 2 * j)
                if lb:
                    assert tail == pytest.approx(0.005, abs=1e-10)
                else:
                    assert tail >= 0.005
