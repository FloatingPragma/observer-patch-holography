"""Replay the four prepared columns by sparse exponentials on the v5 tree."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ....reciprocal_seam_v4.openwave.row_13 import steady_floor as solve
from .embedding import chart, embedding

HERE = Path(__file__).resolve().parent
UNIT = 10**8


def settings(effect):
    """Four individual lines, then the six pairs at relative phases 1 and i."""
    a = np.eye(4)
    probes = list(a)
    for i in range(4):
        for j in range(i + 1, 4):
            probes.extend((a[i] + z * a[j]) / np.sqrt(2) for z in (1, 1j))
    return [round(UNIT * (v.conj() @ effect @ v).real) for v in probes]


def report():
    guide = solve.s.Guide()
    registration = chart()
    assert registration["layers"] == list(map(list, solve.s.LAYERS))
    embedding(guide)
    # The previous eigensolver runs on precisely the compressed generators just checked.
    solution = solve.read()
    solve.verify(
        solution, json.loads(Path(solve.__file__).with_suffix(".json").read_bytes())
    )
    w = guide.data[0]
    sites = np.nonzero(w == 1)[1].reshape(-1, 6)
    adjacent = (sites[:, 1::2] - sites[:, ::2] == 1).all(1)
    ends = (sites[:, -2] == 8) & (sites[:, -1] == 9)
    even = [(np.eye(5) + guide.signs[j]) / 2 for j in (0, 2, 4)]
    t = even[0] @ even[1] @ even[2]
    x = solve.four()[0]
    start = x
    readings = []
    prices = np.zeros(4)

    def gram(data):
        matrix = data.reshape(-1, 4)
        return matrix.conj().T @ matrix

    for layer in registration["layers"]:
        block = x.reshape(-1, 5, 4)
        accepted = t @ block
        readings.append(
            {
                "even": settings(gram(accepted)),
                "adjacent": settings(gram(accepted[adjacent])),
                "split": settings(gram(guide.det @ block)),
                "same": settings(gram(even[-1] @ block[ends]) / 2),
            }
        )
        h = guide.generator(layer)
        prices += np.diag(x.conj().T @ (h @ x)).real
        x = expm_multiply(-1j * h, x)
    z = np.diag(start.conj().T @ x)
    assert np.linalg.norm(x - start * z) < 1e-10
    np.testing.assert_allclose(
        prices, np.array(solution["duration"][:4]) / solution["unit"], rtol=0, atol=3e-9
    )
    return dict(
        **registration,
        unit=UNIT,
        price=np.rint(UNIT * prices).astype(int).tolist(),
        calibration={
            f: sha256(
                Path(solve.__file__).with_name(f + ".json").read_bytes()
            ).hexdigest()
            for f in ("steady_floor", "steady_bridge", "steady_end")
        },
        stops=readings,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
