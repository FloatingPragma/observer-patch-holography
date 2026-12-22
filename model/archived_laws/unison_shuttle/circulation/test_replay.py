"""No Git access needed here. Full prior-simulator replay is a separate CLI."""

import json

import numpy as np
import pytest

from . import replay


def test_only_designated_offers_move():
    original = np.random.default_rng
    proxy = replay.LocalNumPy(replay.Offers(["80" + "00" * 13 + "01"]))
    assert np.random.default_rng is original
    rng = proxy.random.default_rng(4912)
    reference = original(4912)
    np.testing.assert_array_equal(
        rng.integers(7, size=80), reference.integers(7, size=80)
    )
    np.testing.assert_array_equal(rng.permutation(80), reference.permutation(80))
    for t in range(2):
        raw = reference.normal(size=(2, 120))
        if t == 0:
            for e in (0, 119):
                raw[0, e], raw[1, e] = raw[1, e], raw[0, e]
        np.testing.assert_array_equal(rng.normal(size=raw.shape), raw)
        for dim in ((42, 4), 120):
            np.testing.assert_array_equal(
                rng.normal(size=dim), reference.normal(size=dim)
            )
    np.testing.assert_array_equal(
        proxy.random.default_rng([4912, 638]).random(80),
        original([4912, 638]).random(80),
    )
    with pytest.raises(ValueError, match="order"):
        rng.normal(size=120)
    with pytest.raises(ValueError, match="one bit"):
        replay.Offers(["00" * 14])
    with pytest.raises(ValueError, match="source"):
        replay.pinned(b"")


def test_every_archived_offer_sign_and_bad_columns():
    for key, pin in replay.cases().items():
        folder = replay.ARCHIVE / key
        log = json.loads((folder / "home.json").read_bytes())
        with (
            np.load(folder / "pass.npz") as raw,
            np.load(folder / "versions.npz") as versions,
        ):
            tape, book = dict(raw), dict(versions)
        stream = replay.Offers(pin["raw_swaps"])
        stream.integers(7, size=80)
        stream.permutation(80)
        for lo, hi in zip(tape["lo"], tape["hi"], strict=True):
            x, y = stream.normal(size=(2, 120))
            np.testing.assert_array_equal(x > y, lo > hi)
            stream.normal(size=(42, 4))
            stream.normal(size=120)
        replay.compare(folder, pin, log, tape, book)
        bad = tape["close"].copy()
        bad[-1, 0] = np.nextafter(bad[-1, 0], np.inf)
        with pytest.raises(ValueError, match="close"):
            replay.compare(folder, pin, log, dict(tape, close=bad), book)
        with pytest.raises(ValueError, match="seal"):
            replay.compare(folder, pin, log, tape, dict(book, seal=book["seal"] + 1))
