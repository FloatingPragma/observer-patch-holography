"""Check the classifiers and the per-release predictions without selecting a phase branch."""

import gzip
from hashlib import sha256
import json
from math import exp

import numpy as np
import pytest

from model.candidate_laws.duet.experiments.duet_paid import read as saved
from . import inverse, read, run


def test_receipts():
    raw = gzip.decompress((read.BASE / "receipts.json.gz").read_bytes())
    samples, rows = json.loads(raw)
    assert samples == [run.calibration(d) for d in (0, 16)]
    r = read.report()
    assert r["payments"] == 1268380 and r["waits"] == 537190
    assert sum(p["reading"]["charged"] for p in r["panels"]) == 2086
    assert sum(p["errors"] for p in r["panels"]) == 0
    assert all(sum(gain) > 0 for gain in r["gain"].values())
    assert r["panels"][2]["gain"]["none"][0] < 0
    assert r["sha256"] == sha256(raw).hexdigest()
    saved.compare(
        json.loads(json.dumps(r)), json.loads((read.BASE / "results.json").read_bytes())
    )
    for i, (entry, panel) in enumerate(zip(rows, r["panels"], strict=True)):
        n, home, counts, probe, sign, answers = read.parse(entry)
        chosen = counts < read.M * r["calibration"][i // 6]["cut"]
        assert panel["errors"] == int(sum(map(int, sign != chosen)))
        assert np.array_equal(
            n, run.delays(np.random.default_rng([run.SEED, i + 1, 1]), run.N)
        )
        assert panel["paid"] + panel["waits"] == len(answers)
        with pytest.raises(ValueError):
            read.payments(home, probe, answers[:-1])
    assert read.payments([5, 5], [5, 5], b"") == (0, 0)


def test_delay_sets():
    r = inverse.report()
    saved.compare(
        json.loads(json.dumps(r)), json.loads((read.BASE / "inverse.json").read_bytes())
    )
    for p, spec in zip(r["panels"], run.PANELS, strict=True):
        expected = read.design(*spec)
        assert any(lo <= expected["phase"] <= hi for lo, hi in p["phase"])
    assert all(p["common"] for p in r["pairs"])
    assert any(lo < exp(-0.25) < hi for lo, hi in r["common"])


def test_local_source_has_no_exterior_flux():
    from . import potential

    adj, lap, _, _ = potential.operator()
    for i in range(20):
        d = potential.shell(adj, i)
        source = np.eye(20)[i]
        deficit = source / 64
        inside = d <= 1
        assert abs(inside @ lap @ deficit) < 1e-14
        assert inside @ (source - 1 / 20) > 0.5


def test_original_and_repeated_count_diagnostic():
    from . import repeat

    r = repeat.report()
    saved.compare(
        json.loads(json.dumps(r)), json.loads((read.BASE / "repeat.json").read_bytes())
    )
    a, b = r["comparisons"]
    assert a["charged"] == 390
    assert 0.0008 < a["unconditional"] < 0.0009
    assert a["errors"] == b["errors"] == 0
    dist = repeat.distribution(np.array([0.0, 0.25, 0.5]), np.array([0, 1, 2]))
    np.testing.assert_allclose(dist, [0.375, 0.5, 0.125, 0.0], atol=1e-14, rtol=0)
