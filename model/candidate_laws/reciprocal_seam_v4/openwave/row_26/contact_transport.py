"""Read the active part of a duration variation from downstream stock probabilities."""

import json
from pathlib import Path

import numpy as np

from . import member_regions as mr, response_ranges as r

OUT = Path(__file__).with_suffix(".json")
LABELS = (0, 4, 5)
G = mr.RATE


def reader(s, gate, edge):
    """Effects on incoming copies. The only terminal records are stocks and flux."""
    i, j = s.edges[edge]
    left, right = np.asarray(s.words)[:, [i, j]].T
    flux = np.asarray(s.fluxes)[:, edge]
    # The tag is conserved on this contact. Read it at the END.
    tag = flux + 3 * (left == 5)
    pilot = np.choose((left == 4).astype(int) + 2 * (left == 5), (0, 1, 2))
    turn = np.stack([gate * np.exp(2j * np.pi * k * pilot / 3) for k in (0, 1, -1)])
    exchange = np.diag(G * (left != right)).astype(complex)
    stiff = np.zeros_like(exchange)
    signal = np.zeros_like(exchange)
    sensitivity = []
    for index, a in enumerate(LABELS):
        b = LABELS[index - 1]  # orientation with a minus b = 1 modulo three
        report = (left == b) & (right == a)
        for mark in np.unique(tag[report]):
            # Two possible fluxes before the turn, not a hidden input label.
            ea = mark - 3 * int(a == 5)
            eb = mark - 3 * int(b == 5)
            delta = (ea**2 - eb**2) / (2 * mr.PHASE_DENOMINATOR)
            h = np.hypot(G, delta)
            aa = G * delta * (np.sin(h) / h) ** 2
            bb = G * np.sin(2 * h) / (2 * h)
            part = turn[:, report & (tag == mark)]
            zero, plus, minus = part.conj().transpose(0, 2, 1) @ part
            cosine = (2 * zero - plus - minus) / 3
            sine = (plus - minus) / np.sqrt(3)
            x = (aa * cosine - bb * sine) / (aa**2 + bb**2)
            exchange -= G * x
            if 5 in (a, b):
                stiff += G * x
                signal += sine
            sensitivity.append(float(np.hypot(aa, bb)))
    return exchange, stiff, signal, min(sensitivity)


def terminal(s, gate, edge):
    """Receiver only. No link, other endpoint or unordered pair conditioning."""
    i, j = s.edges[edge]
    lower = np.asarray(s.words) == 5
    bank = []
    for sign in (1, -1):
        transfer = gate[lower[:, j]] * np.exp(sign * 0.5j * np.pi * lower[:, i])
        bank.append(transfer.conj().T @ transfer)
    return np.array(bank)


def study(key, field):
    _, sector, gates, _, launch = r.md.second.apparatus(key, field)
    u = gates[1] @ gates[0]
    v = launch[:, 1:]
    count = len(sector.edges)
    exposures = np.zeros((count, len(u), len(u)), complex)
    stiff = np.zeros_like(exposures)
    pulses = np.zeros((count, 2, 3, 3), complex)
    bottom = 1
    discrepancy = 0
    before = np.eye(len(u))
    for layer, gate in zip(sector.layers, gates, strict=True):
        for e, flux in enumerate(np.asarray(sector.fluxes).T):
            price = np.diag(flux**2 / mr.PHASE_DENOMINATOR).astype(complex)
            if e in layer:
                swap, k, predict, conditioning = reader(sector, gate, e)
                bottom = min(bottom, conditioning)
                price += swap
                stiff[e] = before.conj().T @ k @ before
                direct = terminal(sector, gate, e)
                discrepancy = max(
                    discrepancy, np.linalg.norm(predict - (direct[0] - direct[1]) / 2)
                )
                start = before @ u @ v
                pulses[e] = start.conj().T @ direct @ start
            exposures[e] += before.conj().T @ price @ before / 2
        before = gate @ before
    assert discrepancy < 1e-11
    assert np.linalg.norm(exposures - mr.contacts(sector, gates)) < 1e-11
    costs = np.array([r.md.contrast(r.md.finite(u, e), launch) for e in exposures])
    aged = np.array([v.T @ r.md.finite(u, e) @ v for e in stiff])
    late = r.md.sweep(sector, gates)[1]
    assert (
        np.linalg.norm(costs.sum(axis=0) - r.md.contrast(r.md.finite(u, late), launch))
        < 1e-9
    )
    trials = {}
    for name in ("centre", "twinA", "twinB"):
        rho = r.ARMS[name]
        hits = np.einsum("enij,ji->en", pulses, rho).real
        trials[name] = dict(
            delayed_excess=np.einsum("eij,ji->e", costs, rho).real,
            write4_receiver4=hits[3],
            half_difference=(hits[:, 0] - hits[:, 1]) / 2,
        )
    return dict(
        min_sensitivity=bottom,
        trials=trials,
        delayed_stiffness=aged.trace(axis1=1, axis2=2).real / 3,
        tilt_stiffness=aged.diagonal(axis1=1, axis2=2).real @ mr.TILT,
        tilt_exposure=costs.diagonal(axis1=1, axis2=2).real @ mr.TILT,
    )


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (float, np.ndarray)):
        return np.asarray(x).round(10).tolist()
    return x


def report():
    key, homes = r.v.find(r.md.GROUP)
    return clean(
        dict(
            group=r.md.GROUP,
            manifest_sha256=r.v.o.ci.g.PIN,
            orders_sha256=r.v.o.PIN,
            homes=homes.tolist(),
            edges=["02", "45", "01", "24", "35"],
            fields={str(f): study(key, f) for f in (0, -1)},
        )
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
