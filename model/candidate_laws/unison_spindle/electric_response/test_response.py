"""Check both sides of the comparison independently of the reported totals."""
from dataclasses import asdict
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import ndtr

from ...unison import observer
from ...unison_loom import balance, connection
from .. import law, trial_booking as booking
from . import records, report, run
from .apparatus import Experiment

HERE = Path(__file__).parent


def replay(setting):
    log, tape, book = law.settle(2, 114093, experiment=setting)
    a = observer.delivered(log, tape, book, 0, corner_bundle=True)
    b = observer.delivered(log, tape, book, 319, corner_bundle=True)
    assert a[3]['active_sha256'] == b[3]['active_sha256']
    return records.Panel(*a[:3])


def test_contacts_and_drive():
    panel = {k:replay(v) for k, v in run.CONDITIONS.items()}
    quiet = panel['native-quiet']
    control = replay(None)
    assert quiet.info == control.info
    np.testing.assert_array_equal(quiet.signs, control.signs)
    for col in quiet.tape:
        np.testing.assert_array_equal(quiet.tape[col], control.tape[col])
    pulse = Experiment(False, 1).pulse(connection.Mesh(quiet.info))
    D = balance.design(quiet.info)[0]
    j = connection.central(pulse)
    np.testing.assert_array_equal(D@j, 0)
    np.testing.assert_array_equal(j, quiet.drive())
    assert np.vdot(pulse, pulse).real/10 == pytest.approx(j@j/12)
    rows = json.loads((HERE/'results.json').read_bytes())['rows']['114093']
    assert records.pairs(panel) == rows['pair']
    for name in ('feedback', 'native'):
        p = panel[name+'-quiet']
        assert records.counts(p) == rows[name]
        # Check the other endpoint's gain on each word.
        z = balance.observations(p.info, p.tape, p.signs)
        np.testing.assert_array_equal(z[2], p.flux)
        check_visits(p)
    panel['feedback-plus'].opening[1, 0] += .01
    with pytest.raises(AssertionError):
        records.pairs(panel)


def check_visits(p):
    """Walk both endpoint appointment lists from the preceding exchange."""
    m = p.mesh
    check = np.zeros_like(p.odd[1:])
    for t, e in zip(*np.where(p.odd[:-1] & (p.flux[:-1] != 0)), strict=True):
        allowed = True
        for home, pos in zip(m.pair[e], m.slot[e], strict=True):
            for word in p.words[home].ravel()[3*t+pos+1:3*t+pos+3]:
                x, y = word//27, word//9 % 3
                if x != word//3 % 3 or x == y != 1:
                    allowed = False
        check[t, e] = allowed
    np.testing.assert_array_equal(check, p.undisturbed())


def test_complete_book_and_inversion():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    summary = json.loads((HERE/'results.json').read_bytes())
    assert booking.digest(HERE/'manifest.json') == summary['manifest']
    assert len(manifest) == 48
    for seed in run.SEEDS:
        for name, setting in run.CONDITIONS.items():
            row = manifest[run.key(seed, name)]
            assert row['setting'] == asdict(setting) and row['seed'] == seed
            assert row['collider'] == booking.KERNEL
            assert [r['receiver'] for r in row['receipts']] == [0,319]
            assert len({r['active_sha256'] for r in row['receipts']}) == 1
        assert len({manifest[run.key(seed, 'native-'+arm)]['files']['home.json']
                    for arm in ('quiet','plus','minus')}) == 1
    for law_name, r in [('native', 0), ('feedback', 1)]:
        pooled = np.sum([row[law_name] for row in summary['rows'].values()], axis=(0, 1))
        spec = report.summarize(pooled)
        assert spec['counts'] == summary['quiet'][law_name][-1]['counts']
        lo, fit, hi = spec['feedback']
        assert lo < r < hi and lo < fit < hi
        assert ndtr(fit/np.sqrt(3)) == pytest.approx(pooled[1]/pooled[0])
        lo, _, hi = spec['previous_swap']
        assert -1 < lo < 0 < hi < 1
    pairs = [row['pair'] for row in summary['rows'].values()]
    np.testing.assert_array_equal(np.sum([v['marks'] for v in pairs], axis=0), [[13,4],[28,15]])
    assert sum(len(v['events']) for v in pairs) == 19
    assert sum(v['native_contacts'] for v in pairs) == 262560
