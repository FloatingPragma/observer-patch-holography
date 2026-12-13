"""Signed apertures about a neutral nine's measured mean location."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import fragment_shape as f
from ...research.free_records.box import cli

STOPS = (52, 64)


def detectors(w):
    q = np.asarray(f.e.m.Q)[w]
    pos = np.arange(12)
    occupied = w != 0
    u = np.nonzero(w == 4)[1].reshape(-1, 2)
    total = occupied @ pos
    centre9 = total[:, None] - u
    # d in ninths. Excluding an upper changes no charge.
    d = abs(9 * pos - centre9[:, :, None])
    assert (d * occupied[:, None, :] * (pos != u[:, :, None])).max() <= 60
    last = 11 - np.argmax(occupied[:, ::-1], axis=1)
    leading = u[:, 1] == last
    grouped = (occupied.astype(int) + (w == 4)) @ 3**pos
    _, code = np.unique(grouped, return_inverse=True)
    assert len(np.unique(code)) == 2970
    panel = dict(all=np.ones(len(w)), leading=leading)
    signed = []
    for radius in range(1, 7):
        arms = ((d <= 9 * radius) * q[:, None, :]).sum(2) / 3
        signed.append((arms[:, 0] - arms[:, 1]) / 2)
        low, high = arms.min(1), arms.max(1)
        for name, value in (
            ("fair", arms.mean(1)),
            ("low", low),
            ("bias", (2 * low + high) / 3),
            ("leading", arms[:, 1] * leading),
            ("omit_left", arms[:, 0]),
            ("omit_right", arms[:, 1]),
        ):
            panel[f"{name}{radius}"] = value
    return panel, np.array(signed).T, code.ravel()


def bounds(fair, delta):
    """A positive matrix dominating both signs of each geometry's difference."""
    vals, unitary = np.linalg.eigh(fair)
    assert vals[0] > 0
    root = (unitary * np.sqrt(vals)) @ unitary.conj().T
    limits = []
    for y in (np.eye(6), root):
        inv = np.linalg.inv(y)
        val, basis = np.linalg.eigh(inv @ delta @ inv.conj().T)
        b = y @ basis
        envelope = (b * abs(val)[:, None, :]) @ b.conj().transpose(0, 2, 1)
        for sign in (-1, 1):
            assert np.linalg.eigvalsh(envelope + sign * delta).min() > -1e-15
        limits.append(
            [np.linalg.eigvalsh(fair - a * envelope.sum(0))[0] for a in (1, 1 / 3)]
        )
    return np.max(limits, axis=0).tolist()


def shells(effects):
    """Include the central site in shell one, and all remaining sites by seven."""
    out = {}
    for name in ("leading", "fair"):
        zero = np.zeros((6, 6))
        readings = [zero, *(effects[f"{name}{i}"] for i in range(1, 7)), zero]
        for label, sl in (("N", slice(0, 3)), ("P", slice(3, 6))):
            forms = np.diff(readings, axis=0)[:, sl, sl]
            out[f"{name}_{label}"] = dict(
                limits=np.linalg.eigvalsh(forms)[:, [0, -1]].tolist(),
                equal_mix=(forms.trace(axis1=1, axis2=2).real / 3).tolist(),
            )
    return out


def read(mounted=False):
    chart, _ = f.e.m.source(mounted)
    path = f.e.m.route(12, mounted)
    raw = Path(f.__file__).with_suffix(".json").read_bytes()
    parent = json.loads(raw)
    assert chart["manifest_sha256"] == parent["manifest"]
    assert all(parent[k] == value for k, value in path.items())
    layers = path["layers"]
    data, spaces, ids = f.e.m.sector(12)
    v, price, _, _ = f.e.setup(data, spaces, ids)
    panel, signed, code = detectors(data[0])
    table = np.column_stack(list(panel.values())).T
    support = (abs(v) ** 2).sum((1, 2)) > 0
    initial = (
        table[:, support]
        @ (v[support].conj().transpose(0, 2, 1) @ v[support]).reshape(-1, 36)
    ).reshape(-1, 6, 6)
    baseline = shells(dict(zip(panel, initial, strict=True)))
    np.testing.assert_allclose(baseline["leading_N"]["equal_mix"], 0, atol=1e-14)
    transforms = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in f.e.m.colour()]
    gates = [f.e.m.gate(k, data, transforms) for k in range(11)]
    phase = np.exp(-1j * price / 108)[:, None, None]
    series = {}
    perm = code.argsort()
    start = np.r_[0, np.flatnonzero(np.diff(code[perm])) + 1]
    for t in range(1, max(STOPS) + 1):
        v *= phase
        for k in layers[(t - 1) % 4]:
            gates[k](v)
        if t not in STOPS:
            continue
        gram = v.conj().transpose(0, 2, 1) @ v
        effects = dict(
            zip(panel, (table @ gram.reshape(-1, 36)).reshape(-1, 6, 6), strict=True)
        )
        np.testing.assert_allclose(effects["all"], np.eye(6), rtol=0, atol=3e-12)
        np.testing.assert_allclose(
            effects["leading"],
            f.recover(parent["series"][str(t)]["banks"]["terminal_upper"]),
            rtol=0,
            atol=2 / f.UNIT,
        )
        estimates = []
        for r in range(1, 7):
            # A common selection weight for all sign assignments on the same layout.
            delta = np.add.reduceat(
                gram[perm] * signed[perm, r - 1, None, None], start, axis=0
            )
            estimates.append(bounds(effects[f"fair{r}"], delta))
        limits = {
            k: np.linalg.eigvalsh(a)[[0, -1]].tolist() for k, a in effects.items()
        }
        banks = {k: f.measure(a) for k, a in effects.items()}
        series[str(t)] = dict(
            limits=limits, banks=banks, layout_lower=estimates, shells=shells(effects)
        )
    return dict(
        manifest=parent["manifest"],
        fragment_sha256=sha256(raw).hexdigest(),
        **path,
        unit=f.UNIT,
        launch=baseline,
        series=series,
    )


if __name__ == "__main__":
    cli(read, __file__)
