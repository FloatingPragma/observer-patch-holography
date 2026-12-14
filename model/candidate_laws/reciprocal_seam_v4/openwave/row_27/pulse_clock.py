"""Independent terminal colour readings at both ends of a Level 4 release."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from . import port_pulse as port
from ..row_26 import regional as reg

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
N = 768
# Sorted phases of reflection after A. Two paths 3 -> 13 -> 8 and 3 -> 14 -> 8.
PAIRS = ((13, 3), (8, 13), (14, 3), (8, 14))


def preparations():
    states, (a, b) = reg.f.st.src.inputs()
    ref, u, h = (states[name] for name in ("reference", "uniform", "second_harmonic"))
    c, d, e = (reg.f.price(x).sum() for x in (ref, u, h))
    mix = (c - e) / (d - e)
    assert 0 < mix < 1
    matched = mix * u + (1 - mix) * h
    assert abs(reg.f.price(matched).sum() - c) < 1e-12
    return {"reference": ref, "matched": matched, "uniform": u}, a, b, mix


def rates(t, states):
    """Propagate the two pulses independently with the full sweep, preserving all outcomes."""
    w, v = schur(t, output="complex")
    assert abs(w - np.diag(w.diagonal())).max() < 1e-12
    # Same transported ray, chosen as basis element zero by common rotation.
    j = np.arange(243)
    left, right = j // 81 == 0, j % 3 == 0
    detect = np.array([(v.conj().T @ (p[:, None] * v)).T for p in (left, right)])
    # Group identical sweep phases to evaluate the repeated powers economically.
    angles = np.angle(w.diagonal())
    angles[angles < -np.pi + 1e-8] += 2 * np.pi
    roots, labels = np.unique(angles.round(7), return_inverse=True)
    groups = np.eye(len(roots))[labels]
    phase = (angles @ groups) / groups.sum(axis=0)
    assert abs(phase[labels] - angles).max() < 1e-12
    z = np.exp(1j * np.outer(np.arange(N + 1), phase))
    records = {}
    for name, rho in states.items():
        rows = []
        for sign in (1, -1):
            kick = np.exp(sign * 1j * port.ANG * left)
            y = v.conj().T @ (kick[:, None] * rho * kick.conj()) @ v
            table = groups.T @ (detect * y) @ groups
            hits = np.sum((z @ table) * z.conj(), axis=-1)
            assert (
                abs(hits.imag).max() < 1e-11
                and 0 <= hits.real.min() <= hits.real.max() <= 1
            )
            rows.append(np.rint(UNIT * hits.real).astype(int).tolist())
        records[name] = rows
    return records


def decoder(a):
    """Get the signed frequency bank and extraction weights independently of the rates."""
    mirror = np.arange(243).reshape((3,) * 5).T.ravel()
    w = np.sort(np.angle(np.linalg.eigvals(a[mirror])))
    w = np.array([g.mean() for g in np.split(w, np.where(np.diff(w) > 1e-8)[0] + 1)])
    assert len(w) == 20
    roots = np.exp(1j * (w[:, None] - w[None, :]))
    delta = np.angle(roots**2)
    delta[delta < -np.pi + 1e-8] += 2 * np.pi
    freqs = np.unique(delta.round(8))
    assert len(freqs) == 232
    freqs = np.array([delta[abs(delta - x) < 1e-7].mean() for x in freqs])
    lines = np.array([delta[i, j] for i, j in PAIRS])
    signs = np.array([roots[i, j] for i, j in PAIRS])
    assert abs(lines[:2].sum() - lines[2:].sum()) < 1e-12
    for angle, root in zip(lines, signs, strict=True):
        assert abs(roots[abs(delta - angle) < 1e-7] - root).max() < 1e-12
    bank = np.exp(1j * np.outer(np.arange(N), freqs))
    ix = abs(freqs[:, None] - lines).argmin(axis=0)
    eye = np.eye(len(freqs))[ix]
    rows = np.linalg.solve(bank.conj().T @ bank, eye.T).conj().T @ bank.conj().T
    assert abs(rows @ bank - eye).max() < 1e-10
    return lines, signs, rows


def extract(raw, rows):
    """Two receivers, plus the deliberately one-sweep-late end comparison."""
    rates0 = np.asarray(raw) / UNIT
    signed = rates0[0] - rates0[1]
    return rows @ signed[0, :N], rows @ signed[1, :N], rows @ signed[1, 1:]


def read():
    regional = json.loads(reg.OUT.read_bytes())
    assert regional["chart"]["holders"] == list(port.PATH)
    states, a, b, mix = preparations()
    assert abs(regional["uniform_fraction"] / regional["scale"] - mix) < 1e-10
    records = rates(b @ a, states)
    lines, signs, rows = decoder(a)
    return {
        "regional_sha256": sha256(reg.OUT.read_bytes()).hexdigest(),
        "chart": regional["chart"],
        "uniform_fraction": float(mix),
        "scale": UNIT,
        "stops": "0 through 768 sweeps of two counts, inclusive",
        "axes": "pulse + then -, receiver 291 then 480, sweep",
        "frequency_per_sweep": lines.tolist(),
        "row_bound": (np.sqrt(N) * np.linalg.norm(rows, axis=1)).tolist(),
        "hits": records,
        "local_imaginary": {
            name: extract(raw, rows)[0].imag.tolist() for name, raw in records.items()
        },
        "remote_imaginary_after_transfer_removed": {
            name: (extract(raw, rows)[1] / signs).imag.tolist()
            for name, raw in records.items()
        },
    }


if __name__ == "__main__":
    print(json.dumps(read(), separators=(",", ":")))
