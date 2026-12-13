"""Reject every released minimum-price split separately at fixed terminal tags."""

from pathlib import Path
import json
from hashlib import sha256
import numpy as np
from . import escape as e

END = 128
STOPS = tuple(range(4, END + 1, 4))
# Two extra stops and a distinct 16-column split control are outside the veto.


def signals(mounted=False, progress=None, *, last=END + 8):
    chart = e.m.route(12, mounted)
    manifest = e.m.source(mounted)[0]["manifest_sha256"]
    legacy = Path(e.__file__).with_suffix(".json").read_bytes()
    prior = json.loads(legacy)
    assert prior["manifest"] == manifest
    assert all(prior[key] == value for key, value in chart.items())
    data, spaces, ids = e.m.sector(12)
    w, _, _, cuts = data
    start, cost, gap, low = e.setup(data, spaces, ids)
    swaps, d = e.projection()
    # On the signed colour span, the three simultaneous odd answers select
    # precisely the launch tensor. No name assignment is read out.
    projector = np.eye(5)
    for s in swaps[::2]:
        projector = projector @ ((np.eye(5) - s) / 2)
    np.testing.assert_allclose(projector, np.diag([1, 0, 0, 0, 0]), atol=1.0e-13)
    tags = ids[spaces[:, 8] - spaces[:, 0] <= 9].transpose(1, 0, 2, 3).reshape(2, -1)
    assert tags.shape == (2, 2430) and np.unique(tags).size == 4860
    turns = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in swaps]
    gates = [e.m.gate(k, data, turns) for k in range(11)]
    phase = np.exp(-1j * cost / 108)[:, None, None]
    # Another two-sided neutral determinant split. Higher price and the
    # same two vacancies. Choose the first 16 in lexical word order.
    high = gap & (cuts[:, 5] == 0) & (cost == 14)
    hi = np.flatnonzero(high)[:16]
    assert len(hi) == 16 and ((w[hi, :5] == 1).sum(1) == 3).all()
    blocks = {}
    for initial, origin in (
        ("F", 0),
        ("higher", 0),
        ("floor0", 0),
        ("floor1", 1),
        ("floor2", 2),
    ):
        if initial == "F":
            v = start.copy()
        else:
            v = np.zeros((len(w), 5, 16), complex)
            v[hi if initial == "higher" else np.flatnonzero(low), :, np.arange(16)] = d
        stops = {}
        for count in range(origin, last + 1):
            if count > origin:
                v *= phase
                for k in chart["layers"][(count - 1) % 4]:
                    gates[k](v)
            if count % 4 == 0:
                stops[count - origin] = v[tags, 0, :]
                if count in (20, last):
                    flat = v.reshape(-1, v.shape[2])
                    np.testing.assert_allclose(
                        flat.conj().T @ flat, np.eye(v.shape[2]), atol=5e-12, rtol=0
                    )
        blocks[initial] = stops
        if progress:
            progress(initial, stops)
    return dict(
        manifest=manifest, **chart, escape_sha256=sha256(legacy).hexdigest()
    ), blocks


def columns(blocks, side, end=128):
    rejected = np.column_stack(
        [
            w[side]
            for o in range(3)
            for t, w in blocks["floor" + str(o)].items()
            if t <= end
        ]
    )
    older = np.column_stack(
        [
            w[side]
            for o in range(3)
            for t, w in blocks["floor" + str(o)].items()
            if t > end
        ]
    )
    free = np.column_stack([blocks["F"][t][side] for t in STOPS])
    outside = np.column_stack([blocks["F"][t][side] for t in (132, 136)])
    higher = np.column_stack([blocks["higher"][t][side] for t in STOPS])
    return rejected, free, older, higher, outside


RATE = 0.0006
CUT = 1e-9


def remove(v, x):
    return x - v @ (v.conj().T @ x)


def certificate(q, miss, h):
    """One-sided rate bounds from the Bell and split challenges."""
    first = np.sqrt(1552 * h)
    return max(0.0, np.sqrt(q) - np.sqrt(6 * miss) - first) ** 2


def receiver(blocks, side):
    b, f, old, high, late = columns(blocks, side)
    assert b.shape == (2430, 1552)
    u, s, _ = np.linalg.svd(b, full_matrices=False)
    p = u[:, s > CUT]
    y = remove(p, f)
    right = np.arange(f.shape[1]) // 3 % 2 == side

    # First comparison is fixed entirely from the split controls. No
    # launch, age or phase of the tested release enters this projection.
    refused = remove(p, b)
    assert np.linalg.norm(refused) < 1e-9
    q, r, _ = np.linalg.svd(y[:, ~right], full_matrices=False)
    z = q[:, r > CUT]
    target = remove(z, y[:, right])
    g = target.conj().T @ target
    a = np.linalg.eigvalsh(g)
    assert a[0] > RATE
    # Apply both projectors explicitly also on the way back to the input.
    lift = np.linalg.solve(g, target.conj().T).conj().T
    decoder = np.sqrt(RATE) * remove(p, remove(z, lift)).conj().T
    assert np.linalg.norm(decoder, 2) < 1
    leakage = decoder @ b
    answer = decoder @ f
    np.testing.assert_allclose(
        answer[:, right], np.sqrt(RATE) * np.eye(96), rtol=0, atol=2e-12
    )
    np.testing.assert_allclose(answer[:, ~right], 0, rtol=0, atol=2e-12)

    # Keep actual rates on the calibration checks. Every probability here
    # already includes tag failures, orthogonal rejection and abstention.
    def prob(x):
        return float(np.linalg.norm(x) ** 2)

    evidence = dict(
        removed=p.shape[1],
        split_positive_min=float(s[p.shape[1] - 1]),
        removed_cross=z.shape[1],
        cross_positive_min=float(r[z.shape[1] - 1]),
        right_minimum=float(a[0]),
        operator_norm=float(np.linalg.norm(decoder, 2)),
        split_sum=prob(refused),
        decoded_split_sum=prob(leakage),
        raw_floor_128_uniform=prob(blocks["floor0"][128][side]) / 16,
        late_split=prob(decoder @ old[:, 0]),
        late_input=prob(decoder @ late[:, 3 * side]),
        higher_split=prob(decoder @ high[:, -16]),
        higher_raw=prob(remove(p, high[:, -16])),
        residual=prob(y[:, right] - target),
    )
    return evidence, y, answer


def read_blocks(chart, blocks):
    n, p = (receiver(blocks, k) for k in (0, 1))
    tagged = np.vstack([n[1], p[1]])
    output = np.empty((192, 192), complex)
    for k, b in enumerate((n, p)):
        output[np.arange(192) // 3 % 2 == k] = b[2]
    measured = {}
    for j, t in enumerate(STOPS):
        ix = slice(6 * j, 6 * j + 6)
        b = tagged[:, ix]
        amp = output[:, ix]
        bell = float(abs(np.trace(amp[ix]) / 6) ** 2)
        chance = float(np.linalg.norm(amp) ** 2 / 6)
        full = np.linalg.eigvalsh(b.conj().T @ b)
        measured[str(t)] = dict(
            trillionths=e.tomography(b),
            minimum=float(full[0]),
            maximum=float(full[-1]),
            bell=bell,
            pass_rate=chance,
        )
    return dict(
        **chart,
        cut=CUT,
        rate=RATE,
        sides=[n[0], p[0]],
        stops=measured,
        monitored_lower=float(certificate(0.00059, 1.0e-6, 1.0e-8)),
    )


def read(mounted=False):
    return read_blocks(*signals(mounted))


if __name__ == "__main__":
    e.cli(read, __file__)
