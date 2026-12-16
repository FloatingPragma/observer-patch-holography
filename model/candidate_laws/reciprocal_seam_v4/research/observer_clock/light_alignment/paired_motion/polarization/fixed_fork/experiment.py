"""Reconstruct the two charts separately and run the fixed-price comparisons."""

import json

import numpy as np

from ... import survey
from .. import motion, transport
from ..paid_path.experiment import single
from . import balance, fork, spatial


def run():
    data = survey.recover()
    records = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                   contacts=survey.screen_patch.PIN, shots=motion.COPIES, homes={})
    for j, home in enumerate(data.homes):
        ports = transport.build(data, optical=j == 0)
        links, strength = fork.capacity(ports.limit)
        rate = ports.weights.min()
        native = fork.Fork(links, None).native(balance.STOP)
        pair = balance.experiments(links, strength, rate,
                                   np.random.default_rng([2026120202, home, 10]))
        held = spatial.trial(ports, links, strength, pair["training"],
                             np.random.default_rng([2026120202, home, 11]))
        dense = [spatial.occupied(single(ports), links, strength, k) for k in (3, 4, 5)]
        if any(max(row["inverse"], row["error"]) > 1e-12 for row in dense):
            raise ValueError("Check occupied propagation")
        records["homes"][home] = dict(links=links, strength=strength, rate=rate,
                                      pair=pair, held=held, dense=dense, native=native)
    return records


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
