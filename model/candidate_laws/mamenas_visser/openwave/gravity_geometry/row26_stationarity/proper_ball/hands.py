"""Acquire both built-in material clocks independently for every edge and setting."""

import argparse
import hashlib
import math
import numpy as np

from acquire import DESIGN, EDGES, HERE, compare_or_write, law
from model.candidate_laws.mamenas_visser.openwave.row_03.measure import SMALL


def collect():
    digest = hashlib.sha256((HERE / "CLOCK_DESIGN.md").read_bytes()).hexdigest()
    assert digest == "13ce079c13fc55bfb691034e60e62d7b46f857c8615925cd08125a46d2ab5d67"
    seed, n = 261135, 2**34
    rng = np.random.default_rng(seed)
    series = []
    for edge in EDGES:
        for z in (0, 1):
            block = slice(3 * z, 3 * z + 3)
            for s in (0.0, math.sqrt(2)):
                op = law.seam_kraus(edge, s)
                readings = []
                for axis in range(3):
                    stock = np.zeros((6, 6), complex)
                    stock[block, block] = SMALL[axis, 2]
                    delivered = law.channel(op, stock)
                    for analyzer in range(3):
                        chance = [
                            law.probability(delivered[block, block], p)
                            for p in SMALL[analyzer]
                        ]
                        chance.append(law.probability(delivered, law.SECTORS[1 - z]))
                        chance = np.asarray(chance).round(13)
                        assert min(chance) >= 0 and abs(chance.sum() - 1) < 8e-13
                        readings.append(
                            rng.multinomial(n, chance / chance.sum()).tolist()
                        )
                theory = math.acos(
                    np.clip((np.trace(op[z][block, block]).real - 1) / 2, -1, 1)
                )
                series.append(
                    dict(edge=edge, z=z, s=s, counts=readings, native_angle=theory)
                )
    return dict(design=DESIGN, clock_design=digest, seed=seed, n=n, series=series)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    res = collect()
    compare_or_write(HERE / "hands.json.gz", res, cli.parse_args().write)
    print(len(res["series"]), "two-clock comparisons")
