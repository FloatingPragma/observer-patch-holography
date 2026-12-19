"""Thread's read rule, seal verification and matched Shuttle replay."""

from contextvars import Context
from itertools import product
import json

import numpy as np
import pytest

from ..chime import sphere
from ..unison import versions
from ..unison_shuttle import law as shuttle
from . import law, run

KEY = "L1-1481001"


def test_panel_typo_cannot_select_another_opening(tmp_path):
    with pytest.raises(ValueError, match="panel named"):
        run.panel(tmp_path / "phsae")


@pytest.fixture(scope="module")
def small():
    folder = run.ROOT / KEY
    pin = run.manifest()[KEY]
    assert {f: run.booking.digest(folder / f) for f in run.booking.FILES} == pin[
        "files"
    ]
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as tape, np.load(folder / "versions.npz") as book:
        return log, dict(tape), dict(book)


def test_all_local_words():
    # Cover returns to the opening load as well as net changes.
    words, changed, reads = [], [], []
    for first, *peers in product(range(3), repeat=4):
        for winners in product(range(2), repeat=3):
            row = []
            current = first
            moved = False
            for other, win in zip(peers, winners, strict=True):
                own = (current + other + win) // 2
                after = current + other - own
                row.append(27 * current + 9 * other + 3 * own + after)
                moved |= current != own
                current = own
            words.append(row)
            changed.append(moved)
            reads.append(moved and current == 1)
    codes = np.array(words, dtype=np.uint8)
    np.testing.assert_array_equal(law.trigger(codes), reads)
    np.testing.assert_array_equal(versions.changes(codes), changed)
    assert 0 < sum(reads) < sum(changed)
    with versions.active_reads(law.trigger):
        np.testing.assert_array_equal(versions.changes(codes), reads)
        np.testing.assert_array_equal(Context().run(versions.changes, codes), changed)
        with versions.active_reads(versions.load_changes):
            np.testing.assert_array_equal(versions.changes(codes), changed)
        np.testing.assert_array_equal(versions.changes(codes), reads)
    np.testing.assert_array_equal(versions.changes(codes), changed)


def test_archive_matches_shuttle_except_hand(small):
    log, tape, book = small
    assert run.check_copies(*small) == run.manifest()[KEY]["seals"]
    T = log["passes"]
    words = sphere._codes(log).reshape(-1, T, 3).transpose(1, 0, 2)
    fired = law.trigger(words)
    old_fired = versions.changes(words)
    np.testing.assert_array_equal(abs(book["hand"][:T]), fired)
    assert np.any(old_fired & ~fired)
    common = fired & old_fired
    assert common.any()
    for late in (False, True):
        again = law.simulate(log["level"], log["seed"], late=late)
        assert again[0] == log
        for saved, other in zip((tape, book), again[1:], strict=True):
            assert saved.keys() == other.keys()
            for field, value in saved.items():
                np.testing.assert_array_equal(value, other[field], strict=True)
        base, observed, ordinary = shuttle.simulate(
            log["level"], log["seed"], 0, late=late
        )
        assert base == {k: v for k, v in log.items() if k != "law"}
        assert observed.keys() == tape.keys()
        for field, value in tape.items():
            np.testing.assert_array_equal(observed[field], value, strict=True)
        np.testing.assert_array_equal(abs(ordinary["hand"][:T]), old_fired)
        assert np.any(ordinary["hand"][:T][common] != book["hand"][:T][common])
        np.testing.assert_array_equal(ordinary["seal"], book["seal"])
        np.testing.assert_array_equal(abs(ordinary["hand"][T:]), abs(book["hand"][T:]))
        with pytest.raises(ValueError, match="Thread archive"):
            law.audit(base, observed, ordinary)
        # Relabelling both files cannot disguise the wrong trigger.
        with pytest.raises(ValueError, match="wrong read"):
            law.audit(log, observed, {**ordinary, "law": book["law"]})


def test_trigger_errors_restore_default(small):
    log, tape, book = small
    T = log["passes"]
    words = sphere._codes(log).reshape(-1, T, 3).transpose(1, 0, 2)
    expected = versions.load_changes(words)
    mask = law.trigger(words)
    for bad, value in ((mask, 0), (expected & ~mask, 1)):
        broken = {**book, "hand": book["hand"].copy()}
        row, home = np.argwhere(bad)[0]
        broken["hand"][row, home] = value
        with pytest.raises(ValueError, match="wrong read"):
            law.audit(log, tape, broken)
        with pytest.raises(ValueError, match="wrong read"):
            law.deliver(log, tape, broken, 0)
        np.testing.assert_array_equal(versions.changes(words), expected)
    with pytest.raises(ValueError, match="wrong read"):
        versions.audit(log, tape, book)


def test_law_tag_and_seal_checks(small):
    log, tape, book = small
    for label, version in (
        ({**log, "law": "shuttle"}, book),
        (log, {**book, "law": np.array("shuttle")}),
    ):
        with pytest.raises(ValueError, match="Thread archive"):
            law.audit(label, tape, version)
        with pytest.raises(ValueError, match="Thread archive"):
            law.deliver(label, tape, version, 0)
    for field in ("local_root", "active_root", "seal"):
        broken = {**book, field: book[field].copy()}
        broken[field][0] ^= 1
        with pytest.raises(ValueError, match="bad commit"):
            law.audit(log, tape, broken)
        with pytest.raises(ValueError, match="seal|active root"):
            law.deliver(log, tape, broken, 0)
    # Private seal signs are checked even for hands which did not fire at stop.
    broken = {**book, "hand": book["hand"].copy()}
    broken["hand"][book["seal"][0] - 1, 0] *= -1
    with pytest.raises(ValueError, match="seal"):
        law.deliver(log, tape, broken, 0)
    assert run.check_copies(*small) == run.manifest()[KEY]["seals"]
