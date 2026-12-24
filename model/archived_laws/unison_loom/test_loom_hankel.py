"""Check selection, signed slot order, carrier controls and the ideal-law calculation."""
import json

import numpy as np
import pytest

from ..unison_weave import hands
from . import loom_hankel as witness
from . import reader
from .law import HERE


def test_modular_certificate_and_control():
    cert = witness.exact()
    assert cert['prime'] == 101
    assert [v['determinant'] for v in cert['single_write']] == [4, 35, 93, 54, 88, 70]
    assert {v['rank'] for v in cert['single_write']} == {24}
    assert cert['locked_port_rank'] == 5
    assert cert['lie_rank'] == 12


def test_paths_and_signs_against_full_link_decoder():
    saved = json.loads((HERE/'loom_hankel.json').read_text())
    manifest = json.loads((HERE/'manifest.json').read_text())
    events = []
    for key, entry in manifest.items():
        run = witness.trial(key, entry)
        expected = saved['deliveries'][key]
        assert {k: v for k, v in run.items() if k != 'events'} == {
            k: v for k, v in expected.items() if k != 'events'}
        for e, ref in zip(run['events'], expected['events'], strict=True):
            for k in ('home', 'start', 'read', 'length', 'order', 'sign'):
                assert e[k] == ref[k]
            np.testing.assert_allclose(e['contrasts'], ref['contrasts'], rtol=0, atol=1e-14)
            for k, p in e['p_plus'].items():
                assert abs(p-ref['p_plus'][k]) < 1e-12
        info, tape, signs, _ = witness.receive(HERE/'records'/key)
        # Independently follow both endpoints, including every exchange, before
        # selecting a segment. No link rotation can act on an unmoved hand.
        paths = {(p.write, p.end): p for p in hands.paths(info, tape, signs != 0)
                 if p.age in (2, 3) and not p.crossings}
        assert set(paths) == {(e['read'], e['home']) for e in run['events']}
        if not paths:
            continue
        predicted = reader.replay(info, tape, signs != 0, stop=max(paths)[0])['prob']
        for e in run['events']:
            p = paths[e['read'], e['home']]
            assert p.start == e['home'] and p.age == e['length']
            assert [k for k, _ in p.angles] == e['order']*p.age
            np.testing.assert_allclose([z for _, z in p.angles], np.ravel(e['contrasts']),
                                       rtol=0, atol=1e-14)
            assert abs(e['p_plus']['native']-predicted[p.write-1, p.end]) < 1e-12
        events.extend(run['events'])
    assert len(events) == 18 and sum(e['length'] == 3 for e in events) == 1
    pooled = witness.scores(events)
    assert pooled['positive'] == 1
    p = np.array([e['p_plus']['native'] for e in events])
    tail = np.prod(1-p)*(1+(p/(1-p)).sum())
    assert abs(pooled['lower_tail']-tail) < 1e-13
    assert .027 < tail < .029


def test_actual_context_ideal_completion():
    info, tape, signs, _ = witness.receive(HERE/'records'/'L2-7093')
    # Supply only the two comparisons and the public read mask.
    inputs = {k: tape[k] for k in ('lo', 'hi')}
    rows = witness.isolated(info, inputs, signs != 0)
    triple, = [e for e in rows if e['length'] == 3]
    assert (triple['home'], triple['start'], triple['read']) == (210, 3, 5)
    assert 'sign' not in triple
    with pytest.raises(ValueError, match='trigger'):
        witness.isolated(info, inputs, np.zeros_like(signs, bool))
    result = witness.ideal(triple)
    assert result['contrast_signs'] == [[-1]*3, [-1]*3, [-1, 1, -1]]
    np.testing.assert_allclose(result['gram_eigenvalues'], [.4]*5 + [2]*6 + [10],
                               rtol=0, atol=1e-7)
    valid = result['validation']
    assert set(valid['held_labels']) == set(range(12))-set(triple['order'])
    assert valid['max_derivative_error'] < 1e-7
    assert valid['max_probability_error'] < 1e-7
    assert valid['swap_probability_change'] > .4
