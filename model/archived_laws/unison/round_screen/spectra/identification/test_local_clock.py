"""Small offline falsifiers for the two snapshot protocol."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.unison.round_screen import law, receive
from model.candidate_laws.unison.round_screen.spectra.identification import (
    local_clock as reader, verify_local_clock as audit,
)


def test_clock_receipts_pin_the_archive_reader():
    digest = sha256(Path(audit.archive.__file__).read_bytes()).hexdigest()
    for name in ('local_clock', 'local_clock_archive', 'local_clock_replay'):
        receipt = audit.read(audit.HERE / (name + '.json'))
        assert receipt['sources'][audit.archive.__name__] == digest


def test_rows_and_independent_fit():
    rng = np.random.default_rng(763)
    data = rng.normal(size=(74, 9))
    model = reader.train(data)
    x, y = data[:10], data[10:20, :3]
    s = reader.scores(model, x, y)
    other = reader.scores(reader.train(data, independent=True), x, y, independent=True)
    np.testing.assert_allclose(s, other, atol=1e-8, rtol=1e-10)
    for indices in ([2], [6, 8, 0, 8], list(reversed(range(10)))):
        np.testing.assert_allclose(reader.scores(model, x[indices], y[indices]), s[indices])
    y[0] = 100
    np.testing.assert_allclose(reader.scores(model, x, y)[1:], s[1:])
    assert not np.allclose(reader.scores(model, x, y[:, ::-1])[1:], s[1:])
    terminal = reader.train(data, terminal=True)
    np.testing.assert_array_equal(reader.scores(terminal, x, y), reader.scores(terminal, 0*x, y))
    for bad in (np.zeros_like(data), np.full_like(data, np.nan), data[:32]):
        with pytest.raises(ValueError):
            reader.train(bad)


def test_balance_and_boundaries():
    data = np.random.default_rng(10).normal(size=(33, 9))
    assert len(reader.samples(data[:32])[0]) == 0
    assert len(reader.samples(data)[0]) == 1
    banks = reader.trials((reader.train(data), reader.train(data, terminal=True),
                           reader.train(data, independent=True)), data)
    np.testing.assert_array_equal(banks["home"], banks["rotated"])
    for low in (0, 8):
        result = reader.measure(np.zeros((3, 32, 32)), low)
        assert result["exact"] == 3 and result["total"] == 3*(32-low)
        assert result["recall_hits"] == [3]+[0]*(31-low)


def test_delivery_and_unused_fields(tmp_path):
    folder = tmp_path/"L0-1801"
    law.acquire(0, 1801, [], folder)
    log, tape, receipts = receive.both(1801, folder=folder)
    raw = audit.read(folder/"home.json")
    (folder/"receipts.json").write_text(json.dumps(receipts))
    audit.load(tmp_path, 0, 1801, False)
    for home in (0, -1):
        faces = log["faces"]
        original = reader.extract(faces, tape, home)
        narrow = {k: tape[k].copy() for k in ("rate", "close")}
        narrow["rate"][:, :, [0, 3]] = np.nan
        narrow["rate"][:, ~np.isin(np.arange(tape["rate"].shape[1]), faces[home])] = np.nan
        keep = np.isin(reader.response.sides(faces), faces[home]).all(1)
        narrow["close"][:, ~keep] = np.nan
        np.testing.assert_array_equal(original, reader.extract(faces, narrow, home))
    with pytest.raises(ValueError):
        audit.validate(0, 1802, raw, log, tape, receipts)
    tape["rate"][0, 0, 3] = 1
    with pytest.raises(ValueError):
        audit.validate(0, 1801, raw, log, tape, receipts)
    tape["rate"][0, 0, 3] = 0
    receipts["last"]["active_sha256"] = "different"
    with pytest.raises(ValueError):
        audit.validate(0, 1801, raw, log, tape, receipts)
    path = folder/"versions.npz"
    with np.load(path) as arrays:
        book = dict(arrays)
    book["active_root"][0, 0] ^= 1
    np.savez(path, **book)
    with pytest.raises(ValueError):
        audit.load(tmp_path, 0, 1801, False)


def test_counts_and_decisions():
    expected = dict(run="L3-1804", truth=[1, 2], hits=1, total=2)
    for change in (dict(run="L3-2804"), dict(truth=[2, 1]), dict(hits=2), dict(total=1),
                   dict(truth=[1])):
        with pytest.raises(ValueError):
            audit.compare(expected, dict(expected, **change))
    win = dict(effects=dict(delta=.04, better=.01, broken=.01))
    loss = dict(effects=dict(delta=-.01, better=-.01, broken=-.01))
    assert audit.verdict([win]*7, 0)["primary"] == "inconclusive"
    assert audit.verdict([win]*6+[loss]*2, 0)["primary"] == "support"
    assert audit.verdict([win]*5+[loss]*3, 1)["long"] == "reject"
