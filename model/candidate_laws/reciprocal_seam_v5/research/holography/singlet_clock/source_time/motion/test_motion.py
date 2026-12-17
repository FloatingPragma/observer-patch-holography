"""Check the replay, return weights, honest stops and joint assignment controls."""

import json

import numpy as np
import pytest

from ...dimer import ceiling, guides, prepare, trees
from .. import ticks
from . import audit, experiment, limit, reader


def test_reproduction():
    total = 0
    for template in trees.trees():
        tree = template.line()
        for label, item in experiment.simulate(tree):
            expected = audit.read(tree.path.level, label)
            assert json.loads(json.dumps(item)) == expected
            if label == "audit":
                total += np.size(item["held"])
            elif label == "limit":
                total += sum(np.size(x) for x in item.values())
            else:
                total += sum(np.size(x) for x in item["scan"].values())
    assert total <= reader.LIMIT


def independent(a, b, e, k, length):
    """Spectral coefficient extraction on radius .92 in the generating variable."""
    x = .92*np.exp(-2j*np.pi*np.arange(1024)/1024)
    single = 1-(1-x*a)*np.sqrt(1-x*e)/np.sqrt(1-x*b)
    return np.fft.ifft(single**k)[1:length+1]/(.92**np.arange(1, length+1))


@pytest.mark.parametrize("word", experiment.WORDS)
def test_clock_law(word):
    # The variable-length distribution and its phase at the first return.
    for k, length in ((5, 20), (17 if word == "0001011" else 21, 80)):
        p, w = experiment.clock(word, k, length)
        info = ticks.shared.joint(word)
        d = 2*np.prod(info.sum(axis=1))
        seats = np.array([[0, 1, 3], [2, 4, 5]])
        r = (info*np.exp(-1j*(21+len(word)+2*seats)/108)).sum(axis=1)
        u = np.exp(-2j/108)
        a = r.sum()**2*((1+u)/2)**2
        b, e = (r @ r)*((1+u)/2)**2, (r @ r)*((1-u)/2)**2
        np.testing.assert_allclose(p, independent(1, 1-d, 0, k, length), atol=1e-10, rtol=0)
        np.testing.assert_allclose(w, independent(a, b, e, k, length), atol=1e-10, rtol=0)


def test_matching_errors():
    for tree in trees.trees():
        line = tree.line()
        for setting in experiment.FIELDS:
            release = line.release(setting)
            for group in line.groups:
                ceiling.check_entries(release, group, release.layer(group))


def test_agreement():
    previous = json.loads((audit.HERE.parents[1] / "dimer/branches.json").read_bytes())
    wrong = comparisons = 0
    for template, old in zip(trees.trees(), previous["runs"], strict=True):
        level = template.path.level
        m = len(template.path.groups)
        l, h = audit.WINDOWS[level]
        first = None
        for word in experiment.WORDS:
            data = audit.read(level, word)
            result = audit.opening(data)
            v, r = result.window(l, h)
            assert r.max() < .000036
            assert not audit.fixed(level, result).any()
            if first is not None:
                assert np.all(abs(first[0]-v) <= first[1]+r)
            first = (v, r)
            comparisons += v.size
            unpaired = audit.opening(data, shuffled=True)
            wrong += int(audit.fixed(level, unpaired).sum())
            # Original low-resolution arrival counts never enter the timing fit.
            line = old["settings"][0]
            for i, field in enumerate(experiment.FIELDS):
                for t in (l, h):
                    sample = line["reports"][field][line["counts"].index(m*t)]
                    p = sample["together"][0]/previous["copies"]
                    assert abs(v[t-l, 19*i+18]-p) < r[t-l, 19*i+18]+.0008
            rows = list(audit.slopes(result, level, len(template.path.homes)))
            (motion, error, resp, width), background, changed = rows
            assert np.all(motion-error > .78)
            assert background[0][1] > 1 and background[0][0] < .12
            assert max(width.flatten()) < .003
            assert np.all(resp[0, 0]+width[0, 0] < 0)
            assert np.all(resp[1, 0]-width[1, 0] > 0)
            assert np.all(abs(resp[:, 0]-resp[:, 1]) > width.sum(axis=1))
            assert np.all(abs(resp[:, 0]-changed[2][:, 0]) > width[:, 0]+changed[3][:, 0])
            if level == 4:
                gap = abs(resp[:, 0, 0]-resp[:, 0, 1])
                assert gap[0] < width[0, 0].sum()
                assert gap[1] > width[1, 0].sum()
        assert first is not None
    assert (comparisons, wrong) == (4332, 4257)


def test_ambiguities():
    data = audit.read(202, "01")
    with pytest.raises(ValueError, match="winding"):
        audit.opening(data, resolution=2**24)
    scan = data["scan"]
    scan["calibration"][-1] = scan["calibration"][-2]
    with pytest.raises(ValueError, match="phase scan"):
        audit.opening(data)
    result = reader.solve(np.eye(2), np.array([[1., .2], [0., 0.]]), 1e-5)
    assert np.isinf(result.radius[1, 0])
    with pytest.raises(ValueError, match="signal"):
        result.window(1, 2)
    with pytest.raises(ValueError, match="Incompatible"):
        reader.solve(np.eye(2), np.array([[1, 1j], [0, 0]]), 1e-5)
    with pytest.raises(ValueError, match="variance"):
        limit.spreads([[0, 0], [0, 0]], 10, 4)


def differentiated(tree, first, last):
    """Differentiate the input exactly, before taking its position readings."""
    guide = tree.path
    n = len(guide.homes)
    x, y = guides.placements(n)
    u = prepare.beats(guide, guides.Release(n, 1))
    for field in experiment.FIELDS:
        gates = tree.release(field).gates(guide)
        pair = np.column_stack((u, .5j*(x+y)[:, None]*u))
        derivatives = []
        for t in range(1, last+1):
            for gate in gates:
                pair = gate @ pair
            if t >= first:
                dp = 2*(pair[:, :2].conj()*pair[:, 2:]).real
                derivatives.append(dp.T @ np.column_stack((x, y)))
        yield np.polyfit(np.arange(first, last+1),
                         np.reshape(derivatives, (len(derivatives), 4)), 1)[0].reshape(2, 2)


def test_infinitesimal_response():
    for tree in trees.trees():
        level, n = tree.path.level, len(tree.path.homes)
        first, last = audit.WINDOWS[level]
        mid = (first+last)//2
        expected = np.stack(list(differentiated(tree.line(), first, last)))
        for word in experiment.WORDS:
            data = audit.read(level, word)
            fit = limit.decode(data, audit.read(level, "limit"), n)
            chi, radius = limit.slopes(fit, n, first, last)
            assert np.all(abs(expected-chi) < radius)
            assert np.max(radius) < (.00028 if level == 202 else .0057)
            assert np.all(chi[0, 0] < -radius[0, 0])
            assert np.all(chi[0, 1] > radius[0, 1])
            assert np.all(abs(chi[:, :, 0]-chi[:, :, 1]) > radius.sum(axis=2))
            assert np.all(abs(chi[0]-chi[1:]) > radius[0]+radius[1:])
            _, _, secant, width = next(audit.slopes(audit.opening(data), level, n))
            assert np.all(abs(chi[0]-secant[:, 0]) > radius[0]+width[:, 0])
            early, a = limit.slopes(fit, n, first, mid)
            late, b = limit.slopes(fit, n, mid, last)
            assert np.all(abs(early[0]-late[0]) > a[0]+b[0])
            # K advances per two seats so a bare midpoint gradient would shift
            # K by 2q, and a velocity in seats has another factor of two.
            if n == 96:
                assert np.max(abs(chi[0])+radius[0]) < 11
                assert np.max(abs(early[0])+a[0]) < 11
                assert np.min(abs(early[0])-a[0]) > 10
                assert np.max(abs(late[0])+b[0]) < 9
            else:
                assert np.max(abs(chi[0])+radius[0]) < .52
