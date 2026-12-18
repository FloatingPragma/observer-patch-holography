"""Two fresh signs at home 0, compared through a common relay on one sphere."""
import json
from math import exp, expm1, log, log1p

import numpy as np
from scipy.optimize import brentq

from ..unison.versions import hashes
from ..unison_loom import journal_range
from .clock import HERE
from .radar import receive


def packet(parents, payload, roots, launch, relay, m, sign):
    """Trace actual commitments. Alter one sign and isolate one return path."""
    # Last payload byte is the signed read, with -1 encoded as 255.
    first = payload[launch-1].copy()
    if sign not in (-1, 1) or int(first[0, -1]) != sign % 256:
        raise ValueError('not a fresh sign')
    first[0, -1] = (-sign) % 256
    now = hashes(roots[launch-1][parents], first)
    for step in range(m):
        if np.any(now[relay] != roots[launch+step, relay]):
            raise ValueError('target depends on sign too early')
        now = hashes(now[parents], payload[launch+step])
    turn = launch+m
    if np.array_equal(roots[turn, relay], now[relay]):
        raise ValueError('no outward response')
    # Break all parallel paths. Only this relay forwards a different digest.
    copy = roots[turn].copy()
    copy[relay] = now[relay]
    for step in range(m):
        if np.any(copy[0] != roots[turn+step, 0]):
            raise ValueError('relay returned early')
        copy = hashes(copy[parents], payload[turn+step])
    if np.array_equal(copy[0], roots[turn+m, 0]):
        raise ValueError('no relay response')
    return dict(launch=launch, sign=sign, relay_write=turn, return_write=turn+m,
                launch_root=roots[launch, 0].tobytes().hex(),
                relay_root=roots[turn, relay].tobytes().hex(),
                return_root=roots[turn+m, 0].tobytes().hex())


def latest_echo(alpha, gap, lag):
    """Latest early direct return compatible with the late relay's causal bound."""
    if alpha == 0:
        return lag
    budget = exp(-alpha*gap)*(-expm1(-lag*alpha))
    return -log1p(-budget)/alpha


def read(key, meta, target):
    info, tape, signs, receipts = receive(HERE/'records'/key)
    if receipts != meta['receipts']:
        raise ValueError('unknown delivery')
    chain = journal_range.active_chain(info, tape, signs, receipts[0]['active_sha256'])
    out, back = journal_range.ancestry(info['neighbors'], len(signs))
    m = out[target]
    lag = back[target]
    if not m or lag != 2*m:
        raise ValueError('incomplete relay')
    starts = np.flatnonzero(signs[:-lag, 0])+1
    events = []
    for t in starts.tolist():
        outward, returns = journal_range.ancestry(info['neighbors'], len(signs), start=t)
        if outward[target] != m or returns[target] != lag:
            raise ValueError('different dependency time')
        events.append(packet(*chain, t, target, m, int(signs[t-1, 0])))
    gap = int(starts[-1]-starts[0])
    if gap <= 1:
        raise ValueError('need disjoint start bins')
    limit = brentq(lambda a: latest_echo(a, gap, lag)-(lag-1), 0., 1.)
    rate = -log(.999)
    early = latest_echo(rate, gap, lag)
    return dict(relay=target, lag=lag, gap=gap, events=events, upper_HP=limit,
                early_max_at_q999=early, minimum_extra_periods=max(0., lag-1-early))


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    radar = json.loads((HERE/'radar.json').read_bytes())
    return {key: read(key, manifest[key], v['nearest']['home']) for key, v in radar.items()}


if __name__ == '__main__':
    out = report()
    (HERE/'echo.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    for k, v in out.items():
        print(k, v['relay'], [(e['launch'], e['sign']) for e in v['events']],
              v['upper_HP'], v['early_max_at_q999'], v['minimum_extra_periods'])
