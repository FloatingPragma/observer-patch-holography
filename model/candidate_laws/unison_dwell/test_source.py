"""Test the transfer detector against the load gate and a separate Gaussian reader."""
from itertools import product
import json
from pathlib import Path

import numpy as np

from ..chime import sphere
from ..unison import versions
from ..unison.round_screen import geometry, receive
from . import counter, motif, read, source


HERE = Path(__file__).parent


def test_sign_complement_at_every_gate():
    layers = [np.array([[0, 0, 1, 0, 0]]).T]
    for x,y,coin in product(range(3), range(3), range(2)):
        start = np.array([x,y], dtype=np.uint8)
        other = 2-start
        a = sphere._pass(start, layers, np.array([coin]))
        b = sphere._pass(other, layers, np.array([1-coin]))
        np.testing.assert_array_equal(b[:,0], 80-a[:,0])
        np.testing.assert_array_equal(other, 2-start)


def test_transfer_counts_and_clocks():
    saved = json.loads((HERE/"counter_motif.json").read_text())
    scores = json.loads((HERE/"source.json").read_text())
    manifest = json.loads((HERE/"manifest.json").read_text())
    assert len(saved["runs"]) == len(scores["runs"]) == 8
    for m, r in zip(saved["runs"], scores["runs"]):
        assert manifest[r['key']]['variant'] == 'Counter'
        assert [m['receipts']['first'],m['receipts']['last']] == r['receipts']
        assert r['paths'] == len(m["motifs"])
        for k, name in enumerate(('inside','outside')):
            assert sum(x["moved"][k] for x in m["motifs"]) == r['tests'][name]['moves']
        group = r['tests']['all_edges']['on_touched_corners']
        assert group['expected'] == group['inverted']
    assert sum(r['paths'] for r in scores['runs']) == 36
    assert source.combine(scores["runs"]) == scores['combined']
    assert scores['combined']['outside']['moves'] == 12
    assert scores['combined']['both']['moves'] == 25


def test_observed_first_rate_likelihood_and_inversion():
    folder = HERE/'records'/'L1-2302'
    log, tape, signs, _ = read.receive(folder)
    c = geometry.chart(log['faces'])
    G, m2 = read.matrices(c)
    flow = receive.loads(log, {k:v for k,v in tape.items() if k!='lab'})
    rates = tape['rate'][:,:,1]
    shares = counter.replay(c, rates)
    np.testing.assert_array_equal(counter.replay(c,-rates), shares)
    codes = sphere._codes(log).reshape(len(log['faces']),len(rates),3)
    np.testing.assert_array_equal(versions.changes(80-codes), (signs!=0).T)
    n, inside, outside = source.paths(log, flow[0])
    assert n == len(list(motif.motifs(log)))
    def score(impulse):
        return read.likelihood(rates[:1], (impulse@G)[None,:], G, m2, shares[:1],
                               c.edges, action=True, curvature=True)[0,0]
    for mask in [inside,outside,inside+outside,flow[0]]:
        row = source.comparison(rates[0],flow[0]@G,mask@G,source.first_covariance(G,m2),True)
        for k, name in [(1,'omit'),(2,'invert')]:
            difference = score(flow[0])-score(flow[0]-k*mask)
            np.testing.assert_allclose(difference, row[f'full_vs_{name}_nats'],atol=1e-10)


def test_stock_estimator_removes_other_contacts_and_keeps_zeroes():
    received, tape, _, _ = read.receive(HERE/'records'/'L1-2302')
    G, m2 = read.matrices(geometry.chart(received['faces']))
    cov = source.first_covariance(G, m2)
    J = receive.loads(received, {k:v for k,v in tape.items() if k!='lab'})[0]
    record = source.read_stock(received, J@G, J, G, cov)
    assert len(record['edges']) == len(list(motif.motifs(received))) > 0
    np.testing.assert_allclose(record['estimates'], record['transfers'], atol=1.e-10)
    C = np.array(record['covariance'])
    B = G[record['edges']].T
    np.testing.assert_allclose(C @ (B.T @ np.linalg.solve(cov, B)), np.eye(len(C)), atol=1.e-10)
    erased = J.copy()
    erased[record['edges']] = 0
    blank = source.read_stock(received, erased@G, J, G, cov)
    np.testing.assert_allclose(blank['estimates'], 0, atol=1.e-10)
    np.testing.assert_allclose(source.read_stock(received, (2*erased-J)@G, J, G, cov)['estimates'],
                               -J[record['edges']], atol=1.e-10)


def test_reversed_drive_keeps_reported_decisions():
    log,tape,_,_ = read.receive(HERE/'records'/'L1-2302')
    check = source.reverse_control(log, tape, geometry.chart(log['faces']))
    assert check['equal_shares'] == check['reversed_nonzero_rates']
    saved = json.loads((HERE/'source.json').read_text())['runs']
    assert sum(r["reversal"]["equal_contrasts"] for r in saved)==117240
    assert sum(r["reversal"]["equal_shares"] for r in saved)==39660
