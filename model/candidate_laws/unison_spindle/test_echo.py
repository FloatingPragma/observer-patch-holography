"""One proper period for each write at the origin. No distant synchronization."""
import json
import math

import numpy as np

from ..unison import versions
from . import echo
from .clock import HERE


def test_signed_returns():
    got = echo.report()
    saved = json.loads((HERE/'echo.json').read_bytes())
    for key, case in got.items():
        assert saved[key]['events'] == case['events']
        root = HERE/'records'/key
        log = json.loads((root/'home.json').read_bytes())
        with np.load(root/'pass.npz', allow_pickle=False) as t, np.load(
                root/'versions.npz', allow_pickle=False) as b:
            tape, book = dict(t), dict(b)
        snapshots = versions.audit(log, tape, book)
        # Direct reachability with the four recorded parents, including self.
        target = case['relay']
        reached = {0}
        hops = 0
        while target not in reached:
            reached |= {j for i in reached for j in log['neighbors'][i]}
            hops += 1
        assert 2*hops == case['lag']
        starts = np.flatnonzero(book['hand'][:log['passes']-2*hops, 0])+1
        assert starts.tolist() == [e['launch'] for e in case['events']]
        for e in case['events']:
            t = e['launch']
            assert book['hand'][t-1, 0] == e['sign']
            for h, i, label in ((0, t, 'launch'), (target, t+hops, 'relay'),
                                (0, t+2*hops, 'return')):
                assert snapshots[i][h].tobytes().hex() == e[label+'_root']
        assert case['gap'] == starts[-1]-starts[0]
        assert echo.latest_echo(0., case['gap'], case['lag']) == case['lag']
        # Sum the shrinking optical intervals directly at the boundary.
        for da, expected in [(-1.e-9, True), (1.e-9, False)]:
            q = np.exp(-saved[key]['upper_HP']-da)
            lag, gap = case['lag'], case['gap']
            assert (sum(q**i for i in range(lag-1)) <
                    sum(q**i for i in range(gap, gap+lag))) == expected
        early = saved[key]['early_max_at_q999']
        assert abs(.999**gap*sum(.999**i for i in range(lag))
                   - (1-.999**early)/.001) < 1.e-10
        assert (case['upper_HP'] < -math.log(.999)) == (key == 'L2-6093')
    assert got['L2-6093']['minimum_extra_periods'] > .908


def test_active_dependencies_and_packet_times():
    from .echo_view import timeline
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    for key, entry in manifest.items():
        if not key.startswith('L2'):
            continue
        info, record = timeline(key, entry['receipts'])
        t = info['passes']
        counts = np.array(record['counts'])
        with np.load(HERE/'records'/key/'versions.npz') as book:
            by_origin = np.count_nonzero(book['hand'][:t], axis=0)
            assert np.array_equal(counts[:t, 1], (book['hand'][:t, 0] != 0).cumsum())
            assert counts[-1, 1] == by_origin.sum() == entry['signs']
            assert counts[-1, 0] == 320
            assert len(counts) == book['seal'][0]
        assert (counts[:t, 0] == 1).all()
        assert (counts[t:, 2] == counts[t-1, 2]).all()
        assert (np.diff(counts, axis=0) >= 0).all()
        if key == 'L2-6093':
            assert counts[16].tolist() == [1, 6, 548]
            assert counts[t-1].tolist() == [1, 7, 2683]
