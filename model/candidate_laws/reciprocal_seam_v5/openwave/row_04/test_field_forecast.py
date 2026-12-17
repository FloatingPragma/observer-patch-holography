"""Verify the two observing stations and the independent third-home comparisons."""

import json
from itertools import product
from math import exp

import numpy as np

from . import field_forecast as f


def peak(v):
    return np.max(abs(np.asarray(v)))


def test_inverse_and_controls():
    # The exact early records recover all signs, even with no phase code supplied.
    launches = {
        "sharp": [1, 0, 0],
        "0": [0.6, 0.8, 0],
        "pi": [0.6, -0.8, 0],
        "+pi/2": [0.6, 0, 0.8],
        "-pi/2": [0.6, 0, -0.8],
        "mixed": [0.6, 0, 0],
    }
    for case in f.field_sites.cases():
        for homes, _, u in f.panel(case):
            i, j, k = homes
            design = f.model(u, homes)
            _, inverse, target = design
            for op, limit in (
                (inverse, 13.2),
                (target[:, 1:] @ inverse, 5.58),
                (target[:, 2:] @ inverse[1:], 5.59),
            ):
                assert np.linalg.norm(op, np.inf) < limit
            banks = f.responses(case, j)
            mixture = banks["mixed"][f.HELD, k]
            for name, truth in banks.items():
                data = truth[f.EARLY, :][:, [i, j]].T
                pred = f.forecast(design, data)
                late = truth[f.HELD, k]
                if name == "copied":
                    assert peak(pred["prediction"] - late) > 0.179
                    continue
                assert peak(np.subtract(pred["launch"], launches[name])) < 2e-13
                assert peak(pred["prediction"] - late) < 2e-13
                baseline = late if name == "sharp" else mixture
                assert peak(pred["signed"] - (late - baseline)) < 2e-13
                if name not in ("sharp", "mixed"):
                    assert peak(pred["signed"]) > 0.105
                # Time/sign reversal of both preparation and transfer is invisible.
                reverse = f.forecast(f.model(u.conj(), homes), data)
                assert abs(reverse["launch"][2] + pred["launch"][2]) < 1e-13
                assert peak(reverse["prediction"] - late) < 2e-13


def test_held_banks_and_clocks():
    # Check recorded counts without assuming identical binomial RNGs on all hosts.
    saved = json.loads(f.OUT.read_bytes())
    assert saved["manifest"] == f.field_sites.stream.PIN
    assert saved["seed"] == f.SEED and saved["trials"] == f.TRIALS
    assert saved["early_lists"] == f.EARLY and saved["held_lists"] == f.HELD
    assert len(saved["cases"]) == 12
    count = 0
    for case, record in zip(f.field_sites.cases(), saved["cases"], strict=True):
        assert record["tag"] == case["tag"]
        for spec, saved_branch in zip(f.panel(case), record["branches"], strict=True):
            homes, degree, u = spec
            i, j, k = homes
            assert len(set(homes)) == 3
            assert saved_branch["neighbour"] == case["keys"][j]
            assert saved_branch["receiver"] == case["keys"][k]
            assert saved_branch["early"] == [
                [n * degree[h] for n in f.EARLY] for h in (i, j)
            ]
            assert saved_branch["held"] == [n * degree[k] for n in f.HELD]
            rows = saved_branch["rows"]
            for name, truth in f.responses(case, j).items():
                row = rows[name]
                early, held = np.array(row["early"]), np.array(row["held"])
                for actual, ideal in (
                    (early, truth[f.EARLY, :][:, [i, j]].T),
                    (held, truth[f.HELD, k]),
                ):
                    counts = actual * f.TRIALS
                    assert np.all(counts == counts.round())
                    assert np.all((0 <= counts) & (counts <= f.TRIALS))
                    assert peak(actual - ideal) < 0.005
                    count += actual.size
                assert peak(row["ideal"] - truth[f.HELD, k]) < 2e-13
                fit = f.forecast(f.model(u, homes), early)
                for key, value in fit.items():
                    assert peak(np.subtract(value, row[key])) < 2e-13
                gap = peak(held - fit["prediction"])
                assert gap > 0.18 if name == "copied" else gap < 0.00417
            for a, b in (("0", "pi"), ("+pi/2", "-pi/2")):
                half = np.subtract(rows[a]["held"], rows[b]["held"]) / 2
                assert peak(half - rows[a]["signed"]) < 0.004
                assert peak(half + rows[b]["signed"]) < 0.004
    assert count == 17 * 7 * 16
    assert 2 * count * exp(-2 * f.TRIALS * 0.005**2) < 0.008


def test_each_home_forecasts_alone():
    """Fit one four-rate bank at a time. Propagate over every home, lists 0–12."""
    saved = json.loads(f.OUT.read_bytes())
    corners = np.array(list(product((-1, 1), repeat=4)))
    weak = []
    for case, rec in zip(f.field_sites.cases(), saved["cases"], strict=True):
        for (homes, _, u), branch in zip(f.panel(case), rec["branches"], strict=True):
            i, j, k = homes
            banks = f.responses(case, j)
            powers = np.array([np.linalg.matrix_power(u, n) for n in range(13)])
            a, b = powers[:, :, i], powers[:, :, j]
            r, s = abs(a) ** 2 / 2, abs(b) ** 2 / 2
            cross = a.conj() * b
            offset = r + s
            coeff = np.stack([r - s, cross.real, -cross.imag], axis=-1)
            estimates = {}
            for side, site in enumerate((i, j)):
                m = coeff[f.EARLY, site]
                assert np.linalg.svd(m, compute_uv=False)[-1] > 0.00436
                inverse = np.linalg.pinv(m)
                gain = max(np.linalg.norm(inverse @ v) for v in corners) / 2
                assert gain < 177.5
                if gain >= 31.5:
                    weak.append(case["keys"][site])
                for name, row in branch["rows"].items():
                    raw = inverse @ (row["early"][side] - offset[f.EARLY, site])
                    launch = raw / max(1, np.linalg.norm(raw))
                    field = offset + coeff @ launch
                    assert field.min() > -1e-13 and peak(field.sum(axis=1) - 1) < 1e-13
                    error = peak(field[f.HELD, k] - row["held"])
                    if name == "copied":
                        if gain >= 31.5:
                            assert np.linalg.norm(raw) > 30 > 1 + 2 * gain * 0.005
                        else:
                            assert error > (1 + gain) * 0.005
                        continue
                    assert error < 0.0404
                    assert peak(abs(field - banks[name]).sum(axis=1)) / 2 < 0.06
                    if side:
                        assert np.linalg.norm(launch - estimates[name]) / 2 < 0.0692
                    else:
                        estimates[name] = launch
    assert weak == [1511357851]
