"""Can the same angular test detect an unread material contact?"""

import argparse
from itertools import combinations
import json
import numpy as np
from . import acquire as a
from . import read


def probabilities(gate, ij, x, y):
    rho = np.zeros((2, 4, 4), complex)
    for j in (0, 1, 2):
        histories = [
            a.history(gate, ij, bits, (x, y), m, int(j == 2))
            for m in (0, 1)
            for bits in a.BITS
        ]
        gram = (
            np.array(
                [[gate.inner(v, u) for v in histories] for u in histories]
            ).reshape(2, 4, 2, 4)
            / 8
        )
        z = a.native.J[j, 1:]
        rho[0] += np.einsum("m,manb,n->ab", z, gram, z)
        rho[1] += np.einsum("m,mamb,m->ab", z, gram, z)
    for q in rho:
        assert abs(np.trace(q) - 1) < 1e-10 and np.linalg.eigvalsh(q).min() > -1e-10
        # Only the two joint location versus phase comparisons are required.
        yield [
            [int(round(v.real * a.DIV)) for v in np.diag(op @ q @ op.conj().T)]
            for op in (a.KRAUS[1], a.KRAUS[2], a.KRAUS[3], a.KRAUS[6])
        ]


def run(mounted):
    field, pairs, meta = a.native.preparation(
        a.native.LDC, a.native.MANIFEST if mounted else None
    )
    gate = a.native.Instrument(field, pairs)
    rows = []
    for ij in combinations(range(3), 2):
        for k, x in enumerate(a.hadamard(a.T)):
            rows.append([*ij, k, *probabilities(gate, ij, x, (-1) ** np.arange(a.T))])
        for c in (1, 2, 4, 8):
            x = np.repeat([1, -1] * c, a.T // (2 * c))
            rows.append(
                [*ij, -c, *probabilities(gate, ij, x, np.roll(x, a.T // (4 * c)))]
            )
    return dict(
        plan=read.digest(a.HERE / "CONTROL.md"),
        manifest=meta["manifest_sha256"],
        rows=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-only", action="store_true")
    ap.add_argument("--write", action="store_true")
    opt = ap.parse_args()
    data = run(not opt.archive_only)
    p = a.HERE / "contact.json"
    if opt.write:
        with p.open("x") as f:
            f.write(json.dumps(data, separators=(",", ":")) + "\n")
    saved = json.loads(p.read_bytes())
    for i, j in zip(data.pop("rows"), saved.pop("rows"), strict=True):
        assert i[:3] == j[:3]
        np.testing.assert_allclose(i[3:], j[3:], atol=10, rtol=0)
    assert data == saved
    print("108 echo settings and their taped controls verified.")
