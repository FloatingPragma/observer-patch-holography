"""Independent spectral, chronological, velocity and calibration checks."""

import json
from itertools import permutations
import os
from pathlib import Path

import numpy as np
import pytest

from .....seeded_replay import check_draws
from . import bands, experiment as e, line, meters, reader as d


def spectrum(n, angle=np.pi/4):
    k = np.arange(n)*np.pi/n
    w = 2*angle-2*np.arcsin(np.sin(angle)*np.cos(k))
    p = (1+np.cos(np.outer(2*np.arange(n)+1, k))/np.sqrt(1+np.sin(k)**2))/n
    p[:, 0] = 1/n
    return k, w, p


def check_spectrum(u, phase):
    n = len(u)
    _, omega, p = spectrum(n)
    z, cols = np.linalg.eig(u/phase)
    idx = np.argsort(-np.angle(z))
    np.testing.assert_allclose(z[idx], np.exp(-1j*omega), atol=1e-12, rtol=0)
    np.testing.assert_allclose(abs(cols[:, idx])**2, p, atol=1e-11, rtol=0)


def test_all_orders_to_six():
    for n in range(3, 7):
        for order in permutations(range(n-1)):
            u = np.eye(n, dtype=complex)
            for k in order:
                x = u[k:k+2].copy()
                u[k:k+2] = ((1-1j)*x+(1+1j)*x[::-1])/2
            check_spectrum(u, 1)


def test_leakage():
    for n in (12, 24, 48, 96):
        _, w, _ = spectrum(n)
        i, j = np.tril_indices(n, -1)
        gap = (w[i]-w[j])/2
        for width in (n*n//6, n*n):
            f = abs(np.sin(gap*width)/(width*np.sin(gap)))**e.DELAYS
            if width == n*n:
                assert max(f) < 2e-14
            else:
                assert 0 < w[1]*width < np.pi
                assert f[0] > 0.09 and max(f[1:]) < d.LEAK


def test_seven_receipts_and_no_held_offset():
    data = np.asarray(line.survey.read()["receipts"])
    for i in range(7):
        raw = data.copy()
        raw[:, i] = -999
        np.testing.assert_array_equal(line.relative(raw, i), data[:, i]-data[0, i])
        raw[5, (i+1) % 7] += 1
        with pytest.raises(ValueError):
            line.relative(raw, i)


def test_velocity_and_flux_controls():
    doc = json.loads(e.OUTPUT.read_bytes())
    short = doc["shots"]
    assert doc["openings"] == line.register()
    assert doc["seed"] == e.SEED and doc["trials"] == e.TRIALS and doc["speed_trials"] == e.SPEED
    for name in ("sphere96", "world12"):
        base = short[name]["readings"]
        for suffix in ("_empty", "_alternating", "_tilted"):
            changed = short[name+suffix]["readings"]
            d.check_panels(d.rates(changed["P"], len(base["P"][0])), changed)
        for tag in ("_neutral", "_other"):
            changed = short[name+tag]["readings"]
            for key, x in changed.items():
                assert np.max(abs(np.array(base[key])-x)) < 2*d.EPS*e.TRIALS
        assert "E" not in short[name+"_neutral"]["readings"]
        for suffix in ("_tilted", "_empty"):
            with pytest.raises(ValueError, match="No resolved beat"):
                d.read(short[name+suffix])
    rows = doc["velocity"]
    reference = json.loads((line.v.HERE / "readings.json").read_bytes())["reading"]
    for key, row in rows.items():
        assert list(np.array(row["services"])*row["period"]) == reference["rows"]
        p, q = d.speeds(row).values()
        assert abs(p[0]-q[0]) < p[2]+q[2] and abs(5*p[1]-q[1]) < 5*p[3]+q[3]
        if key.endswith(("_tilted", "_empty")):
            assert p[0]+p[2] < 1.3
        elif key.endswith("_alternating"):
            assert 39.8 < p[0]-p[2] < p[0]+p[2] < 40
        else:
            assert 42.6 < p[0]-p[2] < p[0]+p[2] < 42.8
            assert abs(p[1]-reference["velocity_of_mean"]["exact_homes_per_count"]) < p[3]


def test_finite_frequency_and_recoil():
    doc = json.loads(e.OUTPUT.read_bytes())
    jobs = dict(line.runs())
    assert jobs.keys() == doc["shots"].keys()
    for key, row in doc["shots"].items():
        if key.endswith(("_empty", "_alternating", "_tilted")):
            continue
        result = d.read(row)
        assert result["mode"] == 1
        n = len(row["readings"]["P"][0])
        k, w, _ = spectrum(n)
        for tag in ("Q", "gap"):
            lo, _, hi = result[tag]
            assert lo < w[1] < hi
        ref = k[1]**2/(2*w[1])
        a, _, b = result["coefficient"]
        assert a < ref < b and b-a < 0.006
    # A disturbance beyond the first five settings must be caught.
    x = doc["shots"]["world12"]
    x["readings"]["P"][7][0] += e.TRIALS//10
    with pytest.raises(ValueError):
        d.read(x)


def test_oph_raw_release():
    doc = json.loads(e.OUTPUT.read_bytes())
    for key, period, panel, prob in e.rates():
        shot = doc["shots"][key]
        assert shot["period"] == period and panel.keys() == shot["readings"].keys()
        for kind, expected in panel.items():
            got = np.array(shot["readings"][kind])/e.TRIALS
            np.testing.assert_allclose(got, expected, rtol=0, atol=d.EPS)
        if key in doc["velocity"]:
            row = doc["velocity"][key]
            for tag, (a, b) in line.v.calibrations(len(prob[0])).items():
                data = row["panels"][tag]
                np.testing.assert_allclose(np.array(data["last"])/e.SPEED, prob[-1] @ a,
                                           rtol=0, atol=np.sqrt(16/e.SPEED)+1e-10)
                w = b @ np.arange(len(a))
                np.testing.assert_allclose(np.array(data["moment"])/e.SPEED, prob[5:] @ a @ w,
                                           atol=np.sqrt(16/e.SPEED)*np.linalg.norm(w), rtol=0)


def test_collider():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT for the independent Collider replay")
    for module in (e, meters, bands):
        actual = module.experiment(Path(root))
        if module is e:
            check_draws(json.loads(module.OUTPUT.read_bytes()), json.loads(module.render(actual)),
                        "f65c1a1a96a3c1ce0a5303f05b12566176c75297d7f19dc41354cf4f3decc54d")
        else:
            assert module.render(actual) == module.OUTPUT.read_text(encoding="utf-8")
