"""Transfer ruler from actual charge motion, price from independent A returns."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import price_distance as pd

OUT = Path(__file__).with_suffix(".json")


def guide():
    s, words, _ = pd.guide(pd.k.c.waves.wiring(False), 1)
    cells = np.array([np.argmax(words == label, axis=1) // 2 for label in (5, 1)])
    flux = np.array(s.fluxes)[:, [s.edges.index(e) for e in pd.k.EDGES[1::2]]]
    return s, cells, flux


def panel(s, cells, flux, control):
    # Controls modify the generator only. All comparisons and reductions are fixed.
    exchange = 0.8 if control == "transport" else 1.0
    extra = np.zeros(len(flux))
    if control == "transport":
        extra = 0.04 * (np.sin(cells[0]) - np.cos(2 * cells[1]))
    if control == "fine":
        mode = np.sin(5 * np.pi * np.arange(1, 6) / 6) / np.sqrt(3)
        extra = (flux @ mode) ** 2 / 216
    gates = []
    for layer in s.layers:
        h = s._generator(layer)
        if control == "native":
            gates.append(expm(-1j * h))
        else:
            shifted = exchange * h + np.diag((1 - exchange) * s.electric + extra)
            gates.append(expm(-1j * shifted))
    a, b = gates
    # Rows are initial words, columns final words on the unmonitored sweep.
    joint = abs((b @ a).T) ** 2 / len(flux)
    cell_charge = np.eye(6)[cells[1]] - 3 * np.eye(6)[cells[0]]
    current = flux[None] - flux[:, None]
    shifted = cell_charge[None] - cell_charge[:, None]
    zz = np.einsum("xy,xyi,xyj->ij", joint, current, current)
    yz = np.einsum("xy,xyi,xyj->ij", joint, shifted, current)
    # Independent balanced bypass at A alone. Pool sharp launches within cell pairs.
    bins = 6 * cells[0] + cells[1]
    branch = []
    for z in (1, 1j):
        plus = np.sum(abs(np.eye(len(a)) + z * a) ** 2, axis=0) / 4
        branch.append((np.bincount(bins, plus) / np.bincount(bins)).reshape(6, 6))
    # Retain a coherent reference to each subcell alternative. Project both
    # charge-cell registers on the same standing profile and match the reference.
    leg = (np.arange(6) + 0.5) * np.pi / 6
    modes = np.cos(np.outer(np.arange(1, 6), leg)) / np.sqrt(3)
    weights = 1 / np.sqrt(np.bincount(bins)[bins])
    outgoing = a @ np.diag(weights / 6)
    transfers = []
    for mode in modes:
        target = np.diag(weights * mode[cells[0]] * mode[cells[1]])
        transfers.append(abs(np.vdot(target, outgoing)) ** 2)
    return dict(
        transfers=np.round(transfers, 12).tolist(),
        flux=zz.round(12).tolist(),
        mixed=yz.round(12).tolist(),
        bright=np.array(branch).round(12).tolist(),
    )


def recover(row):
    zz = np.array(row["flux"])
    incidence = np.rint(np.linalg.solve(zz, np.array(row["mixed"]).T).T)
    lam, unit = np.linalg.eigh(incidence.T @ incidence)
    real, minus_imag = 2 * np.array(row["bright"]) - 1
    fringe = real - 1j * minus_imag
    action = -np.angle(fringe / fringe[0, 0])
    matrix = -unit.T @ incidence.T @ action @ incidence @ unit
    x = np.column_stack((12 - 3 * lam, lam))
    price, exchange = np.linalg.solve(x[[0, 3]], np.diag(matrix)[[0, 3]])
    prediction = x @ [price, exchange]
    kernel = (unit * prediction) @ unit.T
    predicted = (
        action[:, :1]
        + action[:1, :]
        - np.pad(kernel.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    )
    modes = incidence @ unit / np.sqrt(lam)
    taps = abs(fringe) * np.exp(-1j * predicted)
    passes = abs(np.diag(modes.T @ taps @ modes) / 6) ** 2
    return dict(
        expected_transfers=passes.round(12).tolist(),
        current_floor=float(np.linalg.eigvalsh(zz)[0]),
        fringe_floor=float(np.min(abs(fringe))),
        max_phase=float(np.max(abs(action))),
        wave_number=np.sqrt(lam).round(11).tolist(),
        mixed_action=matrix.round(11).tolist(),
        forecast=(x @ [price, exchange]).round(11).tolist(),
        electric=((np.diag(matrix) - exchange * lam) / x[:, 0]).round(11).tolist(),
        exchange=float(exchange),
    )


def report():
    s, cells, flux = guide()
    panels = {}
    for name in ("native", "transport", "fine"):
        row = panel(s, cells, flux, name)
        panels[name] = dict(records=row, reading=recover(row))
    return dict(
        manifest_sha256=pd.k.c.waves.step.PIN,
        source_sha256=sha256(pd.OUT.read_bytes()).hexdigest(),
        holders=list(pd.k.PATH),
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, separators=(",", ":")))
