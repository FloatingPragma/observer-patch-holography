"""Check both observer charts and compare reorientations in the largest common domain."""

import json

import numpy as np

from ... import survey
from .. import motion, transport
from . import chart, turn


def run():
    data = survey.recover()
    records = dict(manifest=survey.screen_inputs.MANIFEST, extract=survey.screen_inputs.EXTRACT,
                   contacts=survey.screen_patch.PIN, shots=motion.COPIES, homes={})
    first = None
    for j, home in enumerate(data.homes):
        ports = transport.build(data, optical=j == 0)
        part, images, counts = chart.census(ports)
        if first is None:
            first = (part.reports, part.targets, images)
        for previous, other in zip(first, (part.reports, part.targets, images), strict=True):
            np.testing.assert_array_equal(previous, other)
        rng = np.random.default_rng([2026120202, home, 13])
        result = turn.compare(part, images, counts["centre"], rng)
        records["homes"][home] = dict(census=counts, turns=result)
    return records


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
