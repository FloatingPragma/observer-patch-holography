"""Offline observer-centred comparison of a placed chart with actual sign ancestry."""
import json
from pathlib import Path
import sys
import numpy as np

from ..chime import delivery
from ..unison import observer
from .clock import HERE
from .radar import cutoff_events, receive, seal_clock


def timeline(key, receipt):
    folder = HERE/'records'/key
    info, _, signs, receipts = receive(folder)
    if receipts != receipt or receipts[0]['receiver'] != 0:
        raise ValueError('wrong packets')
    log = json.loads((folder/'home.json').read_bytes())
    with np.load(folder/'pass.npz') as tape, np.load(folder/'versions.npz') as book:
        _, routes = delivery.receive(log, list(observer.packets(log, tape, book)), 0)
        seal = int(book['seal'][0])
        terminal = int(book['hand'][seal-1, 0])
    hops = seal_clock.distances(info['neighbors'])[0].astype(int)
    if (sorted((i, d) for i, d, _ in routes) != list(enumerate(hops))
            or seal != len(signs)+max(hops)+1 or abs(terminal) != 1):
        raise ValueError('incorrect arrivals or seal')
    homes = np.arange(len(hops))
    rows = []
    for t in range(1, seal+1):
        active = min(t, len(signs))
        ancestors = np.arange(active)[:, None]+hops < active
        available = (homes == 0) | (len(signs)+hops <= t)
        rows.append([int(available.sum()), int(np.count_nonzero(signs[:active, available])),
                     int(np.count_nonzero(signs[:active]*ancestors))])
    return info, dict(hops=hops.tolist(), writes=len(signs), counts=rows, terminal=terminal)


def build():
    echoes = json.loads((HERE/'echo.json').read_bytes())
    radar = json.loads((HERE/'radar.json').read_bytes())
    charts = json.loads((cutoff_events.HERE/'cutoff_events.json').read_bytes())
    archive = json.loads((HERE/'manifest.json').read_bytes())
    assembled = {}
    for k, echo in echoes.items():
        info, history = timeline(k, archive[k]['receipts'])
        positions = np.array(charts[k]['sites'])[:320, :3]
        path = radar[k]['nearest']['path']
        if path[-1] != echo['relay'] or not all(
                j in info['neighbors'][i] for i, j in zip(path, path[1:])):
            raise ValueError('different relay')
        assembled[k] = dict(x=(positions-positions[0]).tolist(), path=path,
                            echo=echo, **history)
    return (HERE/'echo_viewer.html').read_text().replace(
        'SPINDLE_ROUTES', json.dumps(assembled, separators=(',', ':')))


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(build())
