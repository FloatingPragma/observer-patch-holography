"""Check every enrolled pure arrival law on the untruncated 240-port board."""

from functools import lru_cache
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.executable_model import federation
from ..apparatus import ports
from ..direct import operator

HERE = Path(__file__).resolve().parent


def local_conjugation():
    words = [law.SRC.index((2 - a, 2 - b)) for a, b in law.SRC]
    heads = [0] + [1 + law.LABELS.index((1 - c, -v)) for c, v in law.LABELS]
    perm = [9 * h + i for h in heads for i in words]
    exchange, contrast = law.local_term_parts()
    for op in (exchange, contrast, law.echo()):
        np.testing.assert_allclose(op[np.ix_(perm, perm)], op, atol=2e-14, rtol=0)
    # The reference stays physically at load zero during formation and flight.
    echo = law.echo()[:, 0].reshape(11, 9)
    np.testing.assert_allclose(echo[:, 1:], 0, atol=2e-14)
    code = np.kron(echo[:, [0]], np.eye(9))
    np.testing.assert_allclose(contrast @ code, 0, atol=2e-14)


def run():
    local_conjugation()
    raw = json.loads((HERE / "flights.json").read_bytes())
    car = federation(0)
    x, w, readers = ports(car)
    times = raw["times"]
    errors = []
    max_dimension = 0

    def check(frame, word, t, p):
        n = frame["source"][word][t + 1]
        value = frame["arrived"][word][t + 1] / n
        residual = abs(value - p)
        assert residual <= math.sqrt(math.log(2 * 1024 / 0.01) / (2 * n)) + 2e-9
        errors.append(residual)

    @lru_cache(maxsize=None)
    def source_only(s, t, mark):
        if s != t:
            return np.zeros(len(times))
        h, _, _, head = operator(car, x, w, s, 0, 8, mark, quiet_private=True)
        v = np.zeros(car.n)
        v[w] = 1
        v = np.kron(head, v)
        result = []
        for dt in np.diff([0, *times]):
            v = expm_multiply(-1j * dt * h, v)
            result.append(np.sum(abs(v.reshape(len(head), car.n)[:, x]) ** 2))
        return result

    for s, t, mark in product((-1, 1), (-1, 0, 1), (0, 1)):
        h, loads, lookup, head = operator(car, x, w, s, t, 8, mark, quiet_private=True)
        max_dimension = max(max_dimension, h.shape[0])
        count = loads.shape[1]
        v = np.zeros((count, 2))
        for col, y in enumerate(readers.values()):
            v[lookup[y, w] if t else y, col] = 1
        v = np.kron(head[:, None], v)
        word = 2 * mark + int(t != 0)
        background = source_only(s, t, mark)
        for j, dt in enumerate(np.diff([0, *times])):
            v = expm_multiply(-1j * dt * h, v)
            np.testing.assert_allclose((abs(v) ** 2).sum(axis=0), 1, atol=6e-12, rtol=0)
            p = (abs(v.reshape(len(head), count, 2)[:, loads[x] == 1 + s]) ** 2).sum(
                axis=(0, 1)
            )
            for col, name in enumerate(readers):
                b = raw["boards"]["20_8"][name][str(s)]
                for mode, truth in (
                    ("released", p[col]),
                    ("source_only", background[j]),
                ):
                    check(b[mode]["linked/sparse"][j], word, t, truth)
    return dict(
        verified=len(errors),
        ports=car.n,
        max_dimension=max_dimension,
        largest_absolute_residual=max(errors),
        path_cutoff=False,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
