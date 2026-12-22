import gzip
import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_02.charged_phase_transfer import measure


def test_orthogonal_rays_resolve_phase_at_either_position():
    u, v, host = np.eye(3)
    analyzer = np.stack(((u + 1j*v) / np.sqrt(2), (u - 1j*v) / np.sqrt(2), host), axis=1)
    turns = (np.eye(3), np.eye(3))
    laws = measure.compare_arms(u, v, host, turns, analyzer, 1.)
    plus, minus = laws["retained"]
    assert measure.read_y(plus) == pytest.approx(1.)
    assert measure.read_y(minus) == pytest.approx(-1.)
    # At a fixed output sector, the posted comparator sign identifies the click.
    for word in (1, 2):
        assert plus[0, 0, word, 0] == pytest.approx(.25)
        assert plus[0, 1, word, 1] == pytest.approx(.25)
        assert minus[0, 0, word, 1] == pytest.approx(.25)
        assert minus[0, 1, word, 0] == pytest.approx(.25)
    for arm in measure.ARMS[1:]:
        assert all(abs(measure.read_y(table)) < 1e-12 for table in laws[arm])


def test_count_reader_rejects_inverted_signed_detector():
    receipt = json.loads(gzip.decompress((measure.HERE / "records.json.gz").read_bytes()))
    donors = receipt["donors"]
    assert measure.analyze(donors) == receipt["summary"]
    original = np.asarray(donors[0]["counts"][0]["retained"][0])
    donors[0]["counts"][0]["retained"][0] = original[..., [1, 0, 2, 3]].tolist()
    with pytest.raises(AssertionError):
        measure.analyze(donors)
