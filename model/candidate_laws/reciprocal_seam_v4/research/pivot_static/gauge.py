"""Use a fixed local generator for the outward delivery. Book the original return."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..pivot_gate.circuit import Q, transfer
from ..pivot_gate.detector import (
    cell,
    chart,
    validate,
    delivery,
    records,
    detect,
    operator_state_tables,
)
from ..pivot_gate.phase import compare
from ...runner import check
from .study import G, SEED, RELEASE, PINS

OUT = Path(__file__).with_name("gauge.json")


def send(g, t=2):
    columns = []
    for i, h in zip(cell.LABELS, cell.reference_prices(), strict=True):
        left = validate(g, i)
        right = transfer(left)
        diagonal = np.array([a.f**2 + a.g**2 + h for a in (left, right)]) / 108
        H = G * np.array([[1, -1], [-1, 1]]) + np.diag(diagonal)
        u = expm(-1j * t * H)
        np.testing.assert_allclose(u.conj().T @ H @ u, H, atol=1e-13, rtol=0)
        columns.append(u[:, 0])
    return np.array(columns).T


def conclusive(g, arrival):
    """Re-use the registered type of receiver filter, retaining the missing mass."""
    p = float(min(abs(arrival) ** 2))
    factors = np.sqrt(p) / arrival
    assert max(abs(factors)) <= 1 + 1e-13
    d = arrival * factors
    charts, turns = operator_state_tables()
    raw = turns @ np.asarray(charts)[:, None]
    corrected = np.asarray(charts).conj().transpose(0, 2, 1)[:, None] @ raw
    groups = records(g)
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    values = np.stack(
        [detect(a * d, groups, blades) for a in (raw, corrected)], axis=-1
    )
    return dict(
        success=p,
        refusal=float(np.mean(abs(arrival) ** 2)) - p,
        signed=delivery.strengths(values[delivery.CHART]),
        largest_joint_error=float(np.max(abs(values - p * delivery.parent()))),
    )


def report(mounted=False):
    g, _ = chart(mounted)
    amplitudes = send(g)
    result = compare(g, {"static": amplitudes})
    result["filtered"] = conclusive(g, amplitudes[1])
    result.update(
        release=RELEASE,
        seed=SEED,
        manifest_sha256=PINS[1][0],
        ceiling=[G**2 / (G**2 + (Q[i] ** 2 / 108) ** 2) for i in cell.LABELS],
    )
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    r = report(args.mounted)
    if args.write:
        OUT.write_text(json.dumps(r, indent=2) + "\n")
    check(r, json.loads(OUT.read_text()))
    print(r)
