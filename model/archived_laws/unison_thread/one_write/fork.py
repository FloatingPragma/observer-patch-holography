"""Renew one closing error through the actual Thread stream at an unobserved edge."""

import sys
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.special import ndtr, ndtri
from . import settle as s, mirror, large

SEED = 1643001
PAIR = (394, 441)
EDGE = 906
DIRECT = [55, 394, 441]
FAR = [55, 440, 392]
ARMS = {
    large.KEY + "-" + k: (SEED, moves)
    for k, moves in (("meter", []), ("short", [DIRECT]), ("shortfar", [DIRECT, FAR]))
}


def pin():
    return dict(
        **large.pin(),
        fork=s.digest(s.HERE / "FORK_PLAN.md"),
        previous=s.digest(s.HERE / "large-results.json"),
    )


@contextmanager
def condition():
    used = []
    samples = []

    class Alternate(np.random.Generator):
        count = 0

        def normal(self, *, size):
            raw = super().normal(size=size)
            if size == 1920:
                self.count += 1
                if self.count == 54:
                    u = np.random.default_rng([SEED, 54, *PAIR]).random()
                    before = float(raw[EDGE])
                    raw[EDGE] = -ndtri(ndtr(-5.0) * u)
                    if not 5 < raw[EDGE] < np.inf:
                        raise ValueError("unexpected draw")
                    samples.append((before, float(raw[EDGE])))
            elif size not in ((2, 1920), (642, 4)):
                raise ValueError("wrong stream")
            return raw

    def start(seed):
        if isinstance(seed, int) and seed == SEED:
            used.append(seed)
            return Alternate(np.random.default_rng(seed).bit_generator)
        return np.random.default_rng(seed)

    base = s.shuttle.np
    # Restore the small factory for each of the two complete legal orders.
    with patch.object(
        s.shuttle,
        "np",
        SimpleNamespace(**{**vars(np), "random": SimpleNamespace(default_rng=start)}),
    ):
        yield samples
    if (
        len(used) != 2
        or len(samples) != 2
        or samples[0] != samples[1]
        or s.shuttle.np is not base
    ):
        raise ValueError("different closing draws")


def one(job):
    with condition() as draws:
        name, row = mirror.one(job)
    row["standard_errors"] = list(draws[0])
    return name, row


if __name__ == "__main__":
    s.repeat.generate(Path(sys.argv[1]), Path(sys.argv[2]), ARMS, pin(), task=one)
