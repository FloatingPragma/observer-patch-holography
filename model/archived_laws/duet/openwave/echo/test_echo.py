"""Check both Duet readers and the stopped rate comparisons."""

import gzip
from hashlib import sha256
import json

import numpy as np

from . import analysis, archive, native, reader, release


def test_free_records():
    result = analysis.verify()
    assert (
        result["manifest_sha256"]
        == "3e65196da99e78be606ca63aeea9f85ec434c92df250b8bdad55007f1d8a7a6c"
    )
    assert result["free"] == 751383
    for cell in result["cells"].values():
        assert cell["bearing_error"] <= result["family_bound"]
        assert all(t["cdf_error"] <= result["family_bound"] for t in cell["paths"].values())
    assert result["pressure"]["other_first"] == 338
    for record in result["unthinned"].values():
        assert 0.90 < record["lower"] < 1 < record["upper"] < 1.05


def test_versions_suffice():
    run = next(archive.journal())
    assert json.loads(release.trial(run["key"])) == run
    stamps, faces = reader.books(run)
    original = reader.read(stamps, faces)
    # Versions of the same home remain comparable even when lists arrive backwards.
    for tape in stamps.values():
        tape.reverse()
    assert reader.read(stamps, faces[::-1]) == original


def test_clock_law():
    from scipy.stats import nbinom

    t = np.arange(1024)
    b, c = 0.6**2 * 13 / 600, 0.6 * 11 / 80
    cdf = np.cumsum(np.convolve(nbinom.pmf(t - 2, 2, b / c), nbinom.pmf(t, 8, b / (b + c))))[
        : len(t)
    ]
    np.testing.assert_allclose(analysis.forecast(len(t) - 1), cdf, rtol=0, atol=2e-13)
    assert abs(sum(1 - cdf) - 10 * c / b) < 1e-9


def test_default_detector_and_blank():
    raw = gzip.decompress(native.DATA.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "c0840be7303fd9b16b412768cc9492f5eaf8437d2eaa5b863c589e27dc40fec4"
    )
    report = native.read(raw)
    assert all(c["smallest_tail"] > 0.01 / 24 for c in report["arms"].values())
    assert [t["one_sided"] < 0.005 for t in report["discordance"]] == [True, True, False]
    examples = json.loads(raw)
    for i, key in enumerate(native.keys()):
        if key[-1] == 0:
            assert examples[i] == native.one(key)
