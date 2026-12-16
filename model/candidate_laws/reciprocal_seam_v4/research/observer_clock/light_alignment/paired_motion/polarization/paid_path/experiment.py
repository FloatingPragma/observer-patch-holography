"""Replay both registrations and every retained control on the charged path."""

import json

import numpy as np
from scipy.linalg import expm

from ... import survey
from .. import loop, motion, transport
from . import compiler, crossing, history, path, shutter


def single(ports):
    """Keep both copies. Reflect every attempt at one booking."""
    targets = np.tile([[1], [0]], (1, len(ports.weights)))
    return transport.Ports(np.array([0]), np.zeros((1, 3)), ports.directions,
                           ports.weights, targets)


def run():
    data = survey.recover()
    selected = loop.selection()["selected"]
    costs = shutter.wait_price(selected)
    result = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                  contacts=survey.screen_patch.PIN, shots=motion.COPIES, winding=selected,
                  costs=costs, homes={})
    for i, home in enumerate(data.homes):
        ports = transport.build(data, optical=i == 0)
        q = ports.operator()
        h = transport.hamiltonian(q, costs)

        def stream(index, address=home):
            return np.random.default_rng([2026120202, address, index])

        exchange = crossing.compare(ports, h, stream(7))
        crossing.verify(exchange)
        shots = shutter.trial(ports, q, costs, stream(8))
        pair = history.trial(shots, costs, stream(9))
        control = transport.hamiltonian(single(ports).operator(), costs).toarray()
        check = compiler.audit(expm(-3j*control), path.Line(8, 4))
        if max(check["error"], check["defect"]) > 1e-12:
            raise ValueError("The one-booking occupied release disagrees with the lift")
        capacities = [cap for _, cap in path.cuts(h.shape[0]+2, h.shape[0]//2+1)]
        result["homes"][home] = dict(census=ports.census(), exchange=exchange,
                                     single=check, shots=shots, pair=pair,
                                     reserve=dict(total=sum(capacities), peak=max(capacities)))
    return result


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
