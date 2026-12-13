"""Replay the original signed detector on a stock delivered by the free contact."""

from gzip import decompress
from hashlib import sha256
import json

import numpy as np

from ..reciprocal_seam.coupled.electric_audit import operator_state_tables
from ..reciprocal_seam.coupled.joint_structure import table_probabilities
from ..reciprocal_seam.coupled.native import HERE, TABLE_HASH
from .cell import Q, probe_blades, route

CHART = 30


def parent():
    """The production kernel traces the residual link on the last two blades."""
    raw = decompress((HERE / "tables.bin.gz").read_bytes())
    if sha256(raw).hexdigest() != TABLE_HASH:
        raise ValueError("Wrong booked detector calibration")
    reference = table_probabilities(raw).copy()
    reference[:, :, 22:, :] = 0.5
    return reference


def strengths(plus):
    # Signed differences, with denominators counting every launch.
    m = plus[1:25:2] - plus[2:25:2]
    arms = [m[:, :, a] for a in (0, 1)]
    spectra = [np.linalg.svd(a, compute_uv=False) for a in [*arms, np.hstack(arms)]]
    return dict(
        rank=[int(np.sum(s > 1e-10)) for s in spectra],
        joint_min=float(spectra[-1][-1]),
    )


def detect(turn, delivery, blades):
    """P(arrive, accept, plus), keeping the outward and return link together."""
    # For launch i and final k, the held reference still names i. Arrival
    # writes -q_i. Returning k writes q_k. Only zero net write overlaps idle.
    m = turn * delivery * (Q[:, None] == Q[None, :])
    idle = np.trace(m, axis1=-2, axis2=-1) / 5
    probe = -1j * np.einsum("bij,...tji->...tb", blades, m) / 5
    p = float(np.mean(abs(delivery) ** 2))
    plus = p / 2 + (idle.conj()[..., None] * probe).real
    if plus.min() < -1e-12 or plus.max() > p + 1e-12:
        raise ArithmeticError("Invalid joint probability")
    return plus


def run():
    charts, trials = operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in probe_blades()])
    raw = trials @ np.asarray(charts)[:, None]
    corrected = np.asarray(charts).conj().transpose(0, 2, 1)[:, None] @ raw
    reference = parent()
    stay, arrival = route(2)
    # Success is proportional to the identity on *every* logical input.
    p = float(min(abs(arrival) ** 2))
    filt = np.sqrt(p) / arrival
    delivery = arrival * filt
    if max(abs(filt)) > 1 + 1e-12:
        raise ArithmeticError("Invalid filter")
    exact = np.stack([detect(t, delivery, blades) for t in (raw, corrected)], axis=-1)
    mismatch = float(np.max(abs(exact - p * reference)))
    if mismatch > 5e-12:
        raise ArithmeticError("Delivered response differs from the booked calibration")
    bare = np.stack(
        [detect(t[CHART], arrival, blades) for t in (raw, corrected)], axis=-1
    )
    which = np.zeros_like(arrival)
    # Marking the complete input with an unread pointer dephases the code.
    marked = np.zeros_like(bare)
    for i in range(5):
        which[i] = delivery[i]
        for arm, t in enumerate((raw, corrected)):
            marked[..., arm] += detect(t[CHART], which, blades)
        which[i] = 0
    return dict(
        table_sha256=TABLE_HASH,
        checked_probabilities=exact.size,
        chart=CHART,
        booked=strengths(reference[CHART]),
        free_then_booked=strengths(bare),
        filtered=strengths(exact[CHART]),
        copied_label=strengths(marked),
        unfiltered_max_shift=float(np.max(abs(bare - reference[CHART]))),
        success=p,
        refused=float(np.mean(abs(arrival) ** 2) - p),
        no_arrival=float(np.mean(abs(stay) ** 2)),
        max_joint_residual=mismatch,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
