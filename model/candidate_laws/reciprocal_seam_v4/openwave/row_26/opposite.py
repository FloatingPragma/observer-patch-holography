"""A same-reference first variation with matched bit and sharp charge statistics."""

from hashlib import sha256
import argparse
import json
from pathlib import Path

import numpy as np

from . import relay as r, transfer as t

OUT = Path(__file__).with_suffix(".json")
LINES = np.stack([np.ones(6), [1, -1, -1, 1, 1, -1]], axis=1) / np.sqrt(6)
SHIFTS = (-0.25, 0.0, 0.25)


def entropy(p):
    return -p @ np.log(p)


def evaluate(s, rays, link, f):
    """rays are the six subnormalized columns of an incoherent preparation."""
    odd = np.sum(abs(rays - rays[s.swaps[link]]) ** 2) / 4
    sharp = np.array(
        [np.sum(abs(rays[np.all(f == x, axis=1)]) ** 2) for x in np.unique(f, axis=0)]
    )
    spectrum = np.linalg.eigvalsh(rays.conj().T @ rays)[-4:]
    assert np.all(spectrum > 0) and abs(sum(spectrum) - 1) < 1e-12
    return dict(
        odd=t.ints(odd),
        eigenvalues=t.ints(spectrum),
        entropy=t.ints(entropy(spectrum)),
        mutual_odd=t.ints((1 - spectrum @ spectrum) / 2),
        sharp=t.ints(sharp),
    )


def one(case):
    s, give, _, f, u = r.prepare(case["ranks"])
    link = 2 if case["arrival"] == 9 else 4
    k = s.edges.index(t.EDGES[link])
    stop = 6 if link == 2 else 5
    yes = f[:, link] > 0 if link == 2 else f[:, link] < 0
    v = np.eye(len(s.words))[:, give] @ LINES
    for i in range(4):
        v = u[i] @ v
    y = yes[:, None] * v
    a = v - y
    p = float(np.linalg.norm(y[:, 0]) ** 2)
    for i in range(4, stop):
        assert k not in s.layers[i % 4]
        a = u[i % 4] @ a
        y = u[i % 4] @ y
    assert s.layers[stop % 4] == (k,)
    assert np.max(abs(y[~yes])) < 1e-13 and np.max(abs(a[yes])) < 1e-13
    assert np.linalg.norm(y.conj().T @ y - p * np.eye(2)) < 1e-12
    h = s._generator((k,))

    def energy(x):
        return np.einsum("ij,ij->j", x.conj(), h @ x).real

    work = energy(a) + energy(y) - energy(a + y)
    out = []
    for sign in (-1, 1):
        trials = []
        for x in SHIFTS:
            mark = 0.5 + x * np.array([1, sign])
            columns = np.column_stack(
                [
                    (a + y) * np.sqrt((1 - mark) / 2),
                    a * np.sqrt(mark / 2),
                    y * np.sqrt(mark / 2),
                ]
            )
            trials.append(evaluate(s, columns, k, f))
        out.append(
            dict(
                direction=sign,
                work_slope=t.ints((work[0] + sign * work[1]) / 2),
                trials=trials,
            )
        )
    return dict(
        stop=stop,
        contact=[case["sites"][i] for i in t.EDGES[link]],
        yes=t.ints(p),
        single_slopes=t.ints(work),
        variations=out,
    )


def read():
    raw = r.OUT.read_bytes()
    cases = json.loads(raw)["cases"]
    return dict(
        relay_sha256=sha256(raw).hexdigest(),
        unit=t.UNIT,
        t=list(SHIFTS),
        inputs=["symmetric", "alternating"],
        cases=[one(c) for c in cases],
        stress_calibration=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = json.dumps(read(), indent=2) + "\n"
    if parser.parse_args().write:
        OUT.write_text(data)
    assert OUT.read_text() == data
