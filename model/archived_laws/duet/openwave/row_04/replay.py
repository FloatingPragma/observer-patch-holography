"""Regenerate the original pulse from its seed using Duet, checking every record."""

import gzip
import json

import numpy as np

from ...candidate import MINIMUM2, ExponentialRepair, graph, proposal
from .pulse import ARCHIVE


def replay():
    packet = json.loads(gzip.decompress(ARCHIVE.read_bytes()))["actual"]
    rng = np.random.default_rng(packet["seed"])
    mesh, divergence, cycles = graph()
    law = ExponentialRepair(np.ones(mesh.n, int), mesh, divergence, cycles)
    law.reserve2[:] = MINIMUM2
    law.reserve2[0] += 1
    law.energy2 = law.total()
    law.hands[:] = np.eye(5)[3]
    ticks = [0] * mesh.n
    reached = False
    for n, expected in enumerate(packet["journal"], 1):
        event = proposal(rng, law)
        homes = law.actors(event)
        row, replies = law.compare(event, rng)
        assert list(homes) == expected["homes"]
        assert all(value == expected[key] for key, value in row.items())
        for h, reply, old in zip(homes, replies, expected["quantum"], strict=True):
            assert reply["home"] == h and reply["kind"] == "readiness"
            ticks[h] += reply["answer"] == "ready"
            assert reply["answer"] == old["answer"]
            assert [list(level) for level in reply["store_levels"]] == old["store_levels"]
            np.testing.assert_allclose(reply["probabilities"], old["probabilities"], rtol=0, atol=1e-12)
        assert [ticks[h] for h in homes] == expected["local_ticks"]
        reached = reached or law.reserve2[19] > MINIMUM2
        if reached and law.reserve2[0] > MINIMUM2:
            assert n == len(packet["journal"]) == packet["events"]
            return n
    raise ValueError("Archive ended before the first return via observer 19")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    print(f"Duet reproduced {replay()} archived comparisons from the original seed.")
