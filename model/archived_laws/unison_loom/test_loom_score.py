"""Check the withheld outcomes, causal contrast, scores and cut directly."""
import json

import numpy as np
import pytest

from ..chime import sphere
from ..unison_dwell.read import receive
from ..unison_weave.gate import seats
from . import score, comparison, cut
from .law import HERE, verify
from .reader import replay, layout, S


@pytest.fixture(scope="module")
def sample():
    return receive(HERE/"records"/"L1-6092")[:3]


def test_all_settled_and_delivered():
    assert verify(HERE/'records') == json.loads((HERE/'manifest.json').read_bytes())


def test_conditional_inputs(sample):
    info, tape, signs = sample
    ref = score.observe(info, tape, signs)
    stripped = {"lo": tape["lo"], "hi": tape["hi"]}
    altered = score.observe(dict(info, seed=0), stripped, -signs)
    for key in ref:
        for name in ("prob", "loop", "electric"):
            np.testing.assert_array_equal(ref[key][name], altered[key][name])
    # A change of prediction window cannot change an earlier forecast.
    early = replay(info, stripped, signs != 0, stop=5)
    for name in ("prob", "loop", "electric"):
        np.testing.assert_array_equal(early[name], ref["full"][name][:5])


def test_no_direct_transfer(sample):
    info, tape, signs = sample
    grid = layout(info)
    t = score.WINDOW
    quiet = score.quiet_rings(info, t)
    words = sphere._codes(info).reshape(len(signs.T), len(signs), 3)
    for k in range(t):
        for corner in range(grid.corners):
            ring = [i for i, f in enumerate(info["faces"]) if corner in f]
            ids = [(i, p) for i in ring for p, j in enumerate(info["partners"][i]) if j in ring]
            touched = any(np.any(words[i,:k,p]//27 != words[i,:k,p]//3 % 3) for i,p in ids)
            assert quiet[k, corner] == (k >= 2 and not touched)
    # Without a loop force the same deletion must be completely invisible here.
    def traces(force, source):
        return replay(info, tape, signs, force=force, source=source, stop=t)["loop"][quiet]
    np.testing.assert_allclose(traces(0, 1), traces(0, 0), atol=1e-11)
    assert np.max(abs(traces(1, 1)-traces(1, 0))) > .01


def test_losses(sample):
    info, tape, signs = sample
    a = score.trial(HERE/"records"/"L1-6092")
    oracle = json.loads((HERE/'score.json').read_text())['1']['runs']['L1-6092']
    np.testing.assert_allclose(a["loops"]["gains"]["no_source"],
                               oracle["loops"]["gains"]["no_source"])
    y = tape['rate'][:score.WINDOW]
    cost = []
    for source in (0, 1):
        mean = replay(info, tape, signs, source=source, stop=score.WINDOW)['loop']
        cost.append(S*np.sum((mean-y)**2)/2)
    np.testing.assert_allclose(cost[0]-cost[1], a["loops"]["gains"]["no_source"][0])


def test_cut_and_current(sample):
    info, tape, signs = sample
    hist, measures = cut.contrasts(info, tape)
    np.testing.assert_array_equal(hist, seats(info)[1].sum(axis=0))
    assert measures[0, 0] == measures[1, 0] == hist[:2].sum()
    assert (measures[:, 3] > 0).all()
    # With no extra circulation, perturbing measured closure by one
    # hypothetical unit raises the fitted coefficient by exactly one.
    num, den, var = comparison.reaction(info, tape, signs)
    D, b = cut.design(info)[0], cut.measurement(info, tape)[1]
    perturb = signs[:-1] @ np.sign(b)[:, np.asarray(info["faces"])[:, 0]].T
    assert not np.any(perturb@D.T)
    changed = tape['close'].copy()
    changed[1:] += perturb
    np.testing.assert_allclose(comparison.reaction(info, dict(tape, close=changed), signs),
                               [num+den, den, var])


def test_weighted_determinant():
    rng = np.random.default_rng(118)
    p = rng.uniform(-np.pi, np.pi, (2, 60))
    p[:, 0] = (0, np.pi)
    z = np.exp(1j*p).sum(axis=0)
    det3 = np.exp(-1j*p.sum(axis=0))
    np.testing.assert_allclose(abs(z)**2*(1-det3.real), 2*z.imag**2, atol=1e-14)
