"""Reconstruct paired trajectories with only delivered settings, then score signs."""

from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

from ...chime import ports, sphere
from ...unison_loom import reader
from ...unison_spindle import law
from ..current.read import layers
from .delivery import HERE, ROOTS, PINS, open_copy

WIDTH = 22
GRID = np.linspace(-1, 1, 129)
KEYS = ("t", "i", "j", "q", "first", "sign", "p", "exposure", "grid", "u", "v")


def forecasts(info, tape, perturb=False, *, flux=None, reference=None):
    n = len(info["faces"])
    T = min(WIDTH, info["passes"])
    layout = reader.layout(info)
    a, b = layout.pair.T
    contacts = np.asarray(tape["lab"][:T])
    words = sphere._codes(info).reshape(n, -1, 3)[:, :T].transpose(1, 0, 2).astype(int)
    left = (contacts[:, a] == b[:, None]).argmax(2)
    right = (contacts[:, b] == a[:, None]).argmax(2)
    sides = np.sort(
        np.argsort(layout.pair.ravel(), kind="stable").reshape(n, 3) // 2, axis=1
    )
    diff = tape["lo"][:T] - tape["hi"][:T]
    if perturb:
        diff = np.nextafter(diff, np.copysign(np.inf, diff))
    if flux is None:
        power = ((tape["lo"][:T] + tape["hi"][:T]) / 2) ** 2
        U = np.zeros((T, n))
        for t in range(1, T):
            val = power[max(0, t - 8) : t, sides].mean(axis=(0, 2))
            u = np.maximum(val - 3, 0)
            U[t] = u / (u + 3)
    else:
        # The flux comparison reserves every opening mean and loop meter.
        levels = np.empty_like(diff)
        flux.update(
            levels=levels, gains=np.empty_like(diff), sides=sides, layout=layout
        )
    first = np.zeros(n, dtype=int)
    turns = []
    selected = []
    fired = []
    for t in range(T):
        w = words[t, a, left[t]]
        v = words[t, b, right[t]]
        old, peer, new, out = (w // j % 3 for j in (27, 9, 3, 1))
        assert np.array_equal(27 * peer + 9 * old + 3 * out + new, v)
        assert np.array_equal(old + peer, new + out)
        gain = new - old
        swaps = (gain != 0) & ((old + peer) % 2 == 1)
        count = np.bincount(layout.pair[gain != 0].ravel(), minlength=n)
        fired.append(count != 0)
        pulse = reader.pulses(ports.H[layout.port], np.sqrt(reader.S) * diff[t] / 2)
        if t == 0:
            link = pulse.copy()
            drift = np.zeros_like(pulse)
        if flux is not None:
            levels[t] = drift[:, :3, :3].trace(axis1=1, axis2=2).imag
            flux["gains"][t] = gain
        # Map the free turn at the start of this write to the actual final address.
        op = np.tile(np.eye(5, dtype=complex), (n, 1, 1))
        src = np.arange(n)
        for ids in layers(layout, left[t], right[t]):
            i, j = layout.pair[ids].T
            op[i] = pulse[ids] @ op[i]
            op[j] = reader.adjoint(pulse[ids]) @ op[j]
            edges = ids[swaps[ids]]
            i, j = layout.pair[edges].T
            op[i], op[j] = reader.adjoint(link[edges]) @ op[j], link[edges] @ op[i]
            src[i], src[j] = src[j], src[i]
        turns.append(op)
        if t:
            use = swaps & (count[a] == 1) & (count[b] == 1)
            i, j = a[use], b[use]
            assert np.array_equal(src[i], j) and np.array_equal(src[j], i)
            for h, k, q in ((i, j, old[use] - 1), (j, i, peer[use] - 1)):
                assert np.array_equal(words[t, h, 0] // 27, q + 1)
                assert np.array_equal(words[t, k, -1] // 3 % 3, q + 1)
                selected.extend(zip(np.full(len(h), t), h, k, q, first[h], strict=True))
        first[count != 0] = t + 1
        if t + 1 < T:
            force = reader.loops_and_gradient(layout, link)[1]
            drift += gain[:, None, None] * reader.Y - reader.H * force
            link = link @ reader.drift(drift)
    t, i, j, q, start = np.array(sorted(selected), dtype=int).T
    # For each interval all earlier operations stayed at i. The last
    # operator at j already includes both sides of the single swap.
    matrices = np.stack(turns)
    if reference is not None:
        if flux is not None:
            raise ValueError("reference comparison requires opening exposure")
        reference.update(turns=matrices, U=U)
    rates = np.array([0.0, 0.0, 0.0, 1.0, 0.5, 0.25, -0.5, -1.0])
    if not perturb:
        rates = np.r_[rates, GRID]
    vec = np.tile(reader.RESET[None, :, None], (len(t), 1, len(rates)))
    total = np.zeros(len(t))
    for label in range(T):
        rows = np.flatnonzero((start <= label) & (label <= t))
        if len(rows) == 0:
            continue
        if flux is None:
            exposure = U[label, i[rows]]
        else:
            edges = sides[i[rows]]
            delta = levels[label, edges] - levels[start[rows, None], edges]
            m = (delta**2).mean(axis=1)
            exposure = m / (1 + m)
        total[rows] += exposure
        speed = 1 - exposure[:, None] * rates
        speed[:, 1:3] = [0, 0.5]
        freq = law.THETA * law.FREQUENCIES
        phase = np.exp(-1j * freq[None, :, None] * speed[:, None, :])
        h = phase * (law.BASIS.conj().T @ vec[rows])
        k = np.where(label == t[rows], j[rows], i[rows])
        vec[rows] = (matrices[label, k] @ law.BASIS) @ h
    np.testing.assert_allclose((np.abs(vec) ** 2).sum(1), 1, rtol=0, atol=1e-9)
    p = abs(vec[:, 0] + np.where(j % 2, -1j, 1)[:, None] * vec[:, 3]) ** 2 / 2
    return dict(
        t=t + 1,
        i=i,
        j=j,
        q=q,
        first=start + 1,
        p=p[:, :8],
        u=vec[:, 0, :8] / np.sqrt(2),
        v=vec[:, 3, :8] * np.where(j % 2, -1j, 1)[:, None] / np.sqrt(2),
        grid=p[:, 8:],
        exposure=total,
    ), np.array(fired)


def measure(info, tape, hands):
    d, mask = forecasts(info, tape)
    alt, mask2 = forecasts(info, tape, perturb=True)
    np.testing.assert_array_equal(mask, mask2)
    for name in ("t", "i", "j", "q", "first", "exposure"):
        np.testing.assert_array_equal(d[name], alt[name])
    change = float(np.max(np.abs(alt["p"] - d["p"])))
    assert change < 1e-9
    np.testing.assert_array_equal(abs(hands[: len(mask)]), mask)
    d["sign"] = hands[d["t"] - 1, d["j"]]
    return d, change


def digest(d):
    h = sha256()
    for key in KEYS:
        dtype = "<c16" if key in ("u", "v") else ("<i4" if key in KEYS[:6] else "<f8")
        h.update(d[key].astype(dtype).tobytes())
    return h.hexdigest()


def extract(out, roots):
    out.mkdir(exist_ok=True, parents=True)
    records = {}
    for seed, root, (_, pin) in zip(ROOTS, roots, PINS, strict=True):
        info, tape, hands, manifest = open_copy(root, 0)
        assert manifest == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        d, err = measure(info, tape, hands)
        records[seed] = dict(
            manifest=manifest,
            digest=digest(d),
            pairs=len(d["t"]) // 2,
            perturbation=err,
        )
        np.savez_compressed(out / (seed + ".npz"), **d)
        print(seed, records[seed], file=sys.stderr, flush=True)
        del info, tape, hands
    return dict(
        plan=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(), histories=records
    )


if __name__ == "__main__":
    print(
        json.dumps(
            extract(Path(sys.argv[1]), map(Path, sys.argv[2:])),
            indent=1,
            allow_nan=False,
        )
    )
