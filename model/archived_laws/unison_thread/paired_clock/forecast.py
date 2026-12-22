"""Two independent link and hand predictions from the pre-answer measurements."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import json
import numpy as np

from ...chime import ports
from ...unison_loom import reader, connection
from ...unison_weave.law import PLUS, TEST, setup
from ...unison_spindle import law as spindle
from . import receipt, settle as s

MAX = 12
PAD = 1e-7
HERE = s.HERE
VIEW = HERE / "forecast"


def extend(coeff, axis):
    # Rows 0..2 are ordinary polynomials in one relative triplet phase.
    # The doublet is retained at phase zero here and multiplied at readout.
    a = coeff[:3]
    if np.max(abs(a[:, -1])) > 1e-12:
        raise ArithmeticError("clock overflow")
    slow = axis @ a
    a[:] = slow + np.roll(a - slow, 1, axis=1)


def forward(row, peers, addr, pulses, links):
    _, _, j, k, start, end, _, _ = row
    out = np.zeros((5, MAX + 1), complex)
    out[:, 0] = PLUS
    axis = np.outer(ports.N[1], ports.N[1])
    for t in range(start, end):
        extend(out, axis)
        who = j
        for h in peers[t, j]:
            e = addr[who, h]
            p = pulses[t, e]
            out = (p if who < h else p.conj().T) @ out
            if h == k and t == end - 1:
                out = (links[e] if who < h else links[e].conj().T) @ out
                break
    visits = list(peers[end - 1, k])
    for h in visits[visits.index(j) + 1 :]:
        p = pulses[end - 1, addr[k, h]]
        out = (p if k < h else p.conj().T) @ out
    test = TEST[k % 2].conj()
    return np.r_[test[:3] @ out[:3], test[3:] @ out[3:, 0]]


def backward(row, peers, allocation, delta, layout, links):
    _, _, j, k, start, end, _, _ = row
    # Propagate the detector row backwards. Right multiplication, no conjugation.
    x = np.zeros((MAX + 1, 5), complex)
    x[0, 0] = 1 / np.sqrt(2)
    x[0, 3] = (-1j if k % 2 else 1) / np.sqrt(2)

    def edge(h, v):
        return allocation[min(h, v), max(h, v)]

    def pulse(t, h, v):
        e = edge(h, v)
        z = delta[t, e] * (1 if h < v else -1) / np.sqrt(12)
        return reader.pulses(ports.H[[layout.port[e]]], np.array([z]))[0]

    for h in peers[end - 1, k, ::-1]:
        if h == j:
            break
        x = x @ pulse(end - 1, k, h)
    link = links[edge(k, j)]
    x = x @ (link if j < k else link.conj().T)
    axis = spindle.BASIS[:3, 0]
    for t in range(end - 1, start - 1, -1):
        visits = list(peers[t, j])
        if t == end - 1:
            visits = visits[: visits.index(k) + 1]
        for h in reversed(visits):
            x = x @ pulse(t, j, h)
        projected = (x[:, :3] @ axis)[:, None] * axis.conj()
        shift = x[:, :3] - projected
        projected[1:] += shift[:-1]
        x[:, :3] = projected
    return np.r_[x[:, 0], x[0, 3]] / np.sqrt(2)


def predict(info, tape, rows, gain, words):
    layout = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.ends, layout.pair)
    ids = {tuple(p): i for i, p in enumerate(layout.pair)}
    address = ids | {p[::-1]: i for p, i in ids.items()}
    axis = setup(info)[-1]
    np.testing.assert_array_equal(axis, layout.port)
    peers = tape["lab"]
    delta = tape["lo"][: s.END] - tape["hi"][: s.END]
    z = np.expm1(1j * delta[:, :, None, None] * np.sqrt(connection.S) / 2)
    pulses = np.eye(5) + z * ports.P[axis] + z.conj() * ports.Q[axis]
    u = pulses[0].copy()
    v = reader.pulses(ports.H[layout.port], delta[0] / np.sqrt(12))
    e, f = np.zeros_like(u), np.zeros_like(v)
    a, b = layout.pair.T
    coeff = np.empty((len(rows), MAX + 2), complex)
    other = np.empty_like(coeff)
    for t in range(s.END):
        for i in np.flatnonzero(rows[:, 5] == t + 1):
            coeff[i] = forward(rows[i], peers, address, pulses, u)
            other[i] = backward(rows[i], peers, ids, delta, layout, v)
        if t + 1 == s.END:
            break
        u, e = mesh.step(u, e, gain[t])
        upper = words[t, b, (peers[t, b] == a[:, None]).argmax(1)]
        flux = upper // 27 - upper // 3 % 3
        _, force = reader.loops_and_gradient(layout, v)
        f += flux[:, None, None] * reader.Y - reader.H * force
        v = v @ reader.drift(f)
    bound = np.sum(abs(coeff - other), axis=1)
    error = float(np.max(bound * (2 + bound)))
    if not np.isfinite(error) or error > PAD:
        raise ArithmeticError("disagreeing readers", error)
    return coeff, error


def one(job):
    root, target, key = job
    info, tape = receipt.delivery(key, root)
    rows, gain, words = receipt.observe(key, info, tape)
    coeff, error = predict(info, tape, rows, gain, words)
    dest = target / (key + ".npz")
    np.savez_compressed(dest, rows=rows, coeff=coeff)
    print(key, len(rows), error, flush=True)
    return key, dict(file=s.digest(dest), answers=len(rows), error=error)


def export(root, target):
    target.mkdir(exist_ok=False, parents=True)
    (target / "manifest.json").write_bytes((root / "manifest.json").read_bytes())
    with ProcessPoolExecutor(max_workers=2) as pool:
        meta = dict(pool.map(one, [(root, target, k) for k in s.BOOK]))
    data = dict(manifest=s.digest(root / "manifest.json"), cases=meta)
    (target / "lock.json").write_text(json.dumps(data, indent=1) + "\n")


def load(key, view=VIEW):
    meta = json.loads((view / "lock.json").read_bytes())
    receipt.manifest(view)
    dest = view / (key + ".npz")
    if meta["manifest"] != s.digest(view / "manifest.json") or meta["cases"][key][
        "file"
    ] != s.digest(dest):
        raise ValueError("changed prediction")
    with np.load(dest) as p:
        return p["rows"], p["coeff"]


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
