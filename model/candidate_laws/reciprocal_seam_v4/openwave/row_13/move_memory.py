"""Two-copy coherence retained after an actual ordered, unsplit centre crossing."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import whole_sweep as sweep

a = sweep.a
s = a.s
UNIT = 10**12


def units(x):
    return np.rint(np.asarray(x) * UNIT).astype(int).tolist()


def gram(v):
    return v.conj().T @ v


def comparison(v):
    """Frequencies on four probes and the antisymmetric port, using separate trials."""
    probs = (abs(v @ s.probes()) ** 2).sum(0)
    # All six choices of the first input. The second is either the same
    # or its orthogonal partner. Use an orthonormal chart in the output span.
    r = np.linalg.qr(v, mode="reduced")[1]
    odd = []
    for axes in (
        np.eye(2),
        np.array([[1, 1], [1, -1]]) / np.sqrt(2),
        np.array([[1, 1], [1j, -1j]]) / np.sqrt(2),
    ):
        p, q = (r @ axes).T
        for x, y in ((p, q), (q, p)):
            odd.append([abs(x[0] * z[1] - x[1] * z[0]) ** 2 / 2 for z in (x, y)])
    assert np.max(np.abs(np.array(odd) - [0, np.linalg.det(gram(v)).real / 2])) < 1e-13
    return dict(first=units(probs), odd=units(np.mean(odd, axis=0)))


def measure(data, launch, raw):
    g = a.c.Positive(data)
    idx = sweep.select(data[0]) // 5
    hole = (data[0][idx] == 0).argmax(1)
    even = np.eye(5)
    for k in (0, 2, 4):
        even = even @ (np.eye(5) + g.signs[k]) / 2
    ray = np.linalg.eigh(even)[1][:, -1]

    def read(x):
        return np.einsum("c,icj->ij", ray, x.reshape(-1, 5, 2)[idx])

    turns = [g.layer(links) for links in s.LAYERS]
    prior = turns[1] @ (turns[0] @ launch.reshape(-1, 2))
    reference = turns[2] @ prior
    assert np.linalg.norm(gram(reference) - np.eye(2)) < 1e-10
    free = read(reference)
    before = read(prior)
    results = []
    for rec in raw:
        centre = rec["start"]
        for order in range(3):
            block = np.arange(120 * order, 120 * (order + 1))
            first = block[hole[block] == 9 - centre]
            final = block[hole[block] == centre]
            state = np.zeros((len(data[0]), 5, 2), complex)
            state[idx[first]] = ray[None, :, None] * before[first, None, :]
            after = turns[2] @ state.reshape(-1, 2)
            kept = read(after)[final]
            match = free[final].conj().T @ kept
            item = comparison(kept)
            early = np.asarray(rec["whole_by_order"][order]) / s.UNIT
            assert max(abs(np.array(item["first"]) / UNIT - early)) < 2e-9
            results.append(
                dict(start=centre, order=order, full=item, low=comparison(match))
            )
    return results


def read(mounted=False):
    chart = s.wiring(mounted)
    raw = Path(a.__file__).with_suffix(".json").read_bytes()
    old = json.loads(raw)
    assert all(old[k] == v for k, v in chart.items())
    dn, yn, _ = a.c.mobile.lift()
    dp, yp = a.c.lift(np.column_stack([v for _, _, v in a.c.basis()[-1][:2]]))
    return dict(
        **chart,
        companion=old["companion"],
        unit=UNIT,
        source=sha256(raw).hexdigest(),
        N=measure(dn, yn, old["N"]),
        P=measure(dp, yp, old["P"]),
    )


verify = s.replay("N", "P")

if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
