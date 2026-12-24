"""Rebuild every blind plan after changing the signs and the actual ledger."""
import base64
import hashlib
from itertools import product
import zlib

import numpy as np
import pytest

from ..chime import sphere, ports
from ..unison.candidate import appointments
from ..unison_loom import connection as cn
from . import sky_word as sky
from .test_thermal import compare, saved, MANIFEST


def rewrite(info, edges, dates, word, contrast):
    visits, pairs, ix, _, _ = appointments(info)
    changed = contrast.copy()
    changed[dates-1, edges] = abs(changed[dates-1, edges])*(2*word-1)
    old = sphere._codes(info).reshape(len(visits), -1, 3)
    outputs = []
    for rev in (False, True):
        layers = sphere._layers(pairs, visits, reverse=rev)
        new = old.copy()
        for k in np.unique(dates):
            loads = (old[:, k-1, 0]//27).astype(int)
            for t in (k-1, k):
                new[:, t] = sphere._pass(loads, layers, (changed[t, ix] > 0).astype(int))
                stop = int(np.any(loads == 0))+2*int(np.any(loads == 2))
                assert stop == info['stop_flags'][t+1]
            np.testing.assert_array_equal(loads, old[:, k, -1]//3 % 3)
        outputs.append(new)
    np.testing.assert_array_equal(*outputs)
    raw = outputs[0].tobytes()
    data = dict(info, records=base64.b64encode(zlib.compress(raw)).decode(),
                records_sha256=hashlib.sha256(raw).hexdigest())
    return data, changed


def independent(plan, word):
    mesh = plan['mesh']
    # The other drift, gradient and ring traversal.
    h = ports.H[mesh.port]
    d, v = np.linalg.eigh(h)
    links = (v*np.exp(1j*d*plan['z'][:, None])[:, None])@cn.adj(v)
    field = np.zeros_like(links)
    alt = plan['base'].copy()
    for t, e, bit in zip(plan['k'], plan['edges'], word, strict=True):
        alt[t-1, e] += bit
        alt[t, e] -= bit
    rings = plan['rings']
    result = []
    for t, gain in enumerate(alt):
        loops, grad = rings.evaluate(links)
        if t >= plan['window'].start:
            result.append(cn.channels(loops)[plan['remote']])
        links, field = rings.step(links, field, gain, grad)
    return np.stack(result)


@pytest.mark.parametrize('key', [k for k in MANIFEST if k.startswith('L2')])
def test_frozen_plan_and_detector(key):
    info, tape, _ = sky.rt.receive(key, MANIFEST[key]['receipts'])
    contrast = tape['lo']-tape['hi']
    plan, answer = sky.conceal(info, contrast)
    expected = saved('sky_word')['histories'][key]
    assert answer == expected['observed']
    assert len(plan['remote']) == 156
    compare(sky.trial(key, MANIFEST[key]['receipts']), expected)
    direct = []
    for number, word in enumerate(sky.rt.WORDS):
        inputs = rewrite(info, plan['edges'], plan['k'], word, contrast)
        new, tag = sky.conceal(*inputs)
        assert tag == number
        for name in ('z', 'base', 'k', 'edges', 'remote', 'V', 'source'):
            np.testing.assert_array_equal(new[name], plan[name])
        assert new['window'] == plan['window']
        direct.append(independent(dict(plan, rings=cn.Mesh(info)), word))
    # Construct each marginal explicitly. Project by Gram subtraction.
    common = sum(direct)/8
    delta = np.zeros_like(common)
    for j in range(3):
        for v, word in zip(direct, sky.rt.WORDS, strict=True):
            delta += v*(2*word[j]-1)/8
    delta -= common*((common*delta).sum(-1)/(common**2).sum(-1))[..., None]
    axis = delta/np.linalg.norm(delta, axis=-1, keepdims=True)
    reading = tape['rate'][plan['window'], plan['remote']]
    values = np.einsum('tjc,tjc->tj', axis, reading)
    centered = values-values.mean(axis=1, keepdims=True)
    v = centered.sum(0)@plan['V'][plan['remote']]
    np.testing.assert_allclose(v, expected['moment'], atol=1.e-5, rtol=0.)
    scores = [sum((2*w-1)*(plan['source']@v)) for w in sky.rt.WORDS]
    np.testing.assert_allclose(scores, expected['score'], atol=1.e-5, rtol=0.)
    views = expected['views']
    np.testing.assert_allclose(np.add(views['half0']['score'], views['half319']['score']),
                               scores, atol=1.e-5, rtol=0.)
    for home in (0, 319):
        keep = [j in info['faces'][home] for j in plan['remote']]
        directions = plan['V'][plan['remote']]
        local = values[:, keep].sum(0)@(directions-directions.mean(0))[keep]
        target = views['local'+str(home)]
        assert target['corners'] == sum(keep)
        np.testing.assert_allclose(sky.SIGNS@plan['source']@local, target['score'], atol=1.e-5)


def test_joint_rank():
    report = saved('sky_word')
    rows = list(report['histories'].values())
    score = sum(r['score'][r['observed']] for r in rows)
    all_scores = [sum(values) for values in product(*(r['score'] for r in rows))]
    assert len(all_scores) == report['assignments'] == 4096
    assert sum(v >= score-1.e-8 for v in all_scores) == report['tail'] == 2
    for name, count in report['views'].items():
        lists = [r['views'][name]['score'] for r in rows]
        truth = sum(v[r['observed']] for v, r in zip(lists, rows, strict=True))
        assert sum(sum(a) >= truth-1.e-8 for a in product(*lists)) == count
