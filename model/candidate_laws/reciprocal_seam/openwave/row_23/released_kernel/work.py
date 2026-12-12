"""Follow-up after the phase comparison: directly price a signed final swap."""

import argparse
import json
import numpy as np
from .measure import HERE, T, DIV, BITS, wave, native, swap_term


def collect(mounted):
    field, pairs, metadata = native.preparation(
        native.LDC, native.MANIFEST if mounted else None
    )
    gate = native.Instrument(field, pairs)
    inputs = json.loads((HERE / "records.json").read_bytes())
    C = field.chart.C.toarray().astype(float)
    A = field.chart.area.astype(float)
    h = 1 / 3

    # Q is the independently conserved step quadratic. Compare with the
    # purely electric price at the same instant by subtraction before/after.
    def costs(E, B):
        return np.array([E @ E, E @ E + B @ (A * B) - h * E @ (C @ B)]) / 18

    raw = []
    for i, c, k, *_ in inputs["bank"]:
        R = [j for j in range(3) if j != i]
        for bits in BITS:
            E = gate.kicks[:, R] @ np.array(bits, dtype=float)
            B = np.zeros(len(A))
            old = 0
            for bit in wave(c, k):
                E += (bit - old) * gate.kicks[:, i]
                old = bit
                start = costs(E, B)[1]
                B -= h * (C.T @ E) / A
                E += h * (C @ B)
                assert abs(costs(E, B)[1] - start) < 1e-10
            before = costs(E, B)
            for j, b in zip(R, bits):
                x, y = ([5, 4], [4, 5])[b]
                s = gate.seams[j]
                swap = swap_term(x, y, E[s])
                assert (swap.left, swap.right, swap.amplitude) == (y, x, 1)
                after = E.copy()
                after[s] = swap.flux
                value = costs(after, B) - before
                raw.append(
                    [i, c, k, *bits, j, *np.rint(DIV * value).astype(int).tolist()]
                )
    tail = field.classical(gate.kicks, T + 1, watch=gate.seams)[0][-1]
    return dict(
        manifest_sha256=metadata["manifest_sha256"],
        source=native.sha(HERE / "records.json"),
        last_impulse=np.rint(DIV * tail).astype(int).tolist(),
        prices=raw,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-only", action="store_true")
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    data = collect(not opts.archive_only)
    path = HERE / "work.json"
    if opts.write:
        with path.open("x") as out:
            out.write(json.dumps(data, separators=(",", ":")) + "\n")
    stored = json.loads(path.read_bytes())
    for key in ("prices", "last_impulse"):
        np.testing.assert_allclose(data.pop(key), stored.pop(key), rtol=0, atol=1)
    assert data == stored
    print("All 336 terminal swaps verified in both price conventions.")
