"""Check the replay against the generator. No private object enters a prediction."""
import json

import numpy as np

from ...chime import ports
from ...unison_loom import law as loom, reader
from . import apparatus, routes


def replay(folder, spindle, *, instrument=None, budgets=None):
    log = json.loads((folder/'home.json').read_bytes())
    with np.load(folder/'pass.npz') as tape, np.load(folder/'versions.npz') as hands:
        tape, hands = dict(tape), dict(hands)
    mesh = reader.layout(log)
    links = reader.replay(log, tape, hands['hand'], stop=routes.PREFIX, report=True)['U']
    errors = []

    base = apparatus.SpindleTraveller if spindle else apparatus.LoomTraveller
    if instrument is not None and not issubclass(instrument, base):
        raise ValueError('incompatible instrument')

    class Compare(instrument or base):
        def interact(self, codes, turns, link, flux):
            k = len(errors)
            if k < len(links):
                z = (tape['lo'][k]-tape['hi'][k])/np.sqrt(12)
                u = reader.pulses(ports.H[mesh.port], z)
                errors.append(max(np.linalg.norm(d, axis=(1, 2)).max()
                                  for d in (u-turns, links[k]-link)))
            super().interact(codes, turns, link, flux)

    copy, fields, book = loom.simulate(2, log['seed'], exchange=Compare,
                                       hand_stream=638 if spindle else 637)
    if copy != log or len(errors) != len(links):
        raise ValueError('different repair or prefix')
    for actual, expected in ((fields, tape), (book, hands)):
        if actual.keys() != expected.keys():
            raise ValueError('different columns')
        for col in actual:
            np.testing.assert_array_equal(actual[col], expected[col], strict=True)
    err = float(max(errors))
    if not 0 <= err < 1.e-9 or 4*len(mesh.visits)*sum(errors) > 5.e-7:
        raise ArithmeticError(f'unstable operator reconstruction for {folder.name}, {err}')
    if budgets is not None:
        # A path has at most one pulse and one link in each visit layer.
        budgets.extend(2*len(mesh.visits)*e for e in errors)
    return err
