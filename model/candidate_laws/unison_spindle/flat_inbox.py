"""Check a regular ball centred at the receiver using two measured channels."""
import json
from pathlib import Path

import numpy as np

from ..unison_loom import surface
from . import growing_view as view, horizon, incoming, thermal
from .clock import HERE


def reports(log, tape):
    frame = surface.frame(log)
    d = surface.forcing(log, tape, frame)
    return dict(opening=((tape['lo']+tape['hi'])/2)@frame['P'],
                close=tape['close']@frame['P'], loop=d['g']*frame['k']/3,
                k=frame['k'], alpha=frame['alpha'], j=d['j'])


def flat(d, grid):
    y, difference, template = horizon.observations(d)
    # Remove the homogeneous span for the flat continuation. Use the same
    # nuisance removal for the cancelled signal. Neither uses electric data
    # in choosing the columns.
    bases = [horizon.templates(template,l,0.) for l in (1,2)]
    def test(rows):
        args = [basis.T@rows[:,band] for basis,band in zip(bases,thermal.BANDS,strict=True)]
        return horizon.direction(*args,grid)
    return dict(flat=test(y), cancel=test(difference), unit_radius=horizon.interior(d,0.,1.))


def report():
    root = HERE/'clock_replica'
    manifest = root/'manifest.json'
    if view.trial_booking.digest(manifest) != view.PINS['check']:
        raise ValueError('different bookings')
    data = {}
    for key,row in json.loads(manifest.read_bytes()).items():
        log,tape,_ = view.clock_trial.read(root,key,row)
        data[key] = reports(log,tape)
    grid = horizon.monomials(horizon.axes(horizon.NGRID))
    tests = {k:flat(d,grid) for k,d in data.items()}
    return dict(manifest=view.PINS['check'], transfer=incoming.combine([incoming.panel(d) for d in data.values()]),
                tests=tests, threshold=.05/8,
                resolved=[k for k,v in tests.items() if v['flat']['any_tail']<.05/8],
                cancel=[k for k,v in tests.items() if v['cancel']['any_tail']<.05/8])


if __name__ == '__main__':
    result = report()
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2,allow_nan=False)+'\n')
    print(result['transfer'], result['resolved'], result['cancel'])
