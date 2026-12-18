"""Offline observer-centred comparison of a placed chart with actual sign ancestry."""
import json
from pathlib import Path
import sys
import numpy as np

from .clock import HERE
from .radar import cutoff_events, receive, seal_clock


def build():
    echoes = json.loads((HERE/'echo.json').read_bytes())
    radar = json.loads((HERE/'radar.json').read_bytes())
    charts = json.loads((cutoff_events.HERE/'cutoff_events.json').read_bytes())
    archive = json.loads((HERE/'manifest.json').read_bytes())
    assembled = {}
    for k, echo in echoes.items():
        info, _, signs, receipts = receive(HERE/'records'/k)
        if receipts != archive[k]['receipts']:
            raise ValueError('wrong packets')
        positions = np.array(charts[k]['sites'])[:320, :3]
        path = radar[k]['nearest']['path']
        if path[-1] != echo['relay'] or not all(
                j in info['neighbors'][i] for i, j in zip(path, path[1:])):
            raise ValueError('different relay')
        assembled[k] = dict(x=(positions-positions[0]).tolist(), path=path,
                            hops=seal_clock.distances(info['neighbors'])[0].tolist(),
                            signs=[np.flatnonzero(x).tolist() for x in signs],
                            writes=len(signs), echo=echo)
    return (HERE/'echo_viewer.html').read_text().replace(
        'SPINDLE_ROUTES', json.dumps(assembled, separators=(',', ':')))


if __name__ == '__main__':
    Path(sys.argv[1]).write_text(build())
