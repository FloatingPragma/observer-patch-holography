"""A local first return. Keep the unseen three homes coherent on every branch."""

import json
from pathlib import Path

import numpy as np

from ..row_26 import response_ranges as r

OUT = Path(__file__).with_suffix(".json")
SITES = (0, 2, 3)
READ = ("0", "70", "350", "770")
SCORE = ("0", "240", "350", "770", "1110", "1530", "2640", "3550")
SEPARATE = {0: [-1, -0.6, 0.8], -1: [-0.7, -0.6, 1]}
PILOT = r.coordinates(r.Q.T @ r.PILOTS @ r.Q)


def effects(amp):
    return amp.conj().swapaxes(-2, -1) @ amp


def monitor(key, field):
    """The only branch index is the sequence of three-bit local reports."""
    _, sector, gates, lower, launch = r.md.second.apparatus(key, field)
    assert sector.edges[0] == (0, 2)
    flag = lower[:, SITES] @ [4, 2, 1]
    assert np.array_equal(flag == 0, launch[:, 0] > 0)
    masks = (flag == np.arange(1, 8)[:, None])[..., None]
    sweep = gates[1] @ gates[0]
    labels, live = [""], launch[None, :, 1:]
    odd, even = {}, {}
    for _ in range(4):
        amp = sweep @ live
        back = amp * (flag == 0)[None, :, None]
        hit = (back - back[:, sector.swaps[0]]) / 2
        names = [s + "0" for s in labels]
        odd.update(zip(names, effects(hit), strict=True))
        even.update(zip(names, effects(back - hit), strict=True))
        live = (amp[:, None] * masks).reshape(-1, *amp.shape[1:])
        labels = [s + str(j) for s in labels for j in range(1, 8)]
        yield odd.copy(), even.copy(), effects(live)


def calibrated(events):
    """Rows multiply (m,r). Blank and phase convention from the four pilots."""
    events = np.asarray(events)
    blank = (r.S @ events @ r.S).real
    rates = np.einsum("pij,hji->ph", r.PILOTS, events).real
    return np.linalg.solve(PILOT, rates - blank).T


def panel(key, field):
    steps = list(monitor(key, field))
    odd, even, tail = steps[2]
    early = calibrated(list(odd.values()))
    read = calibrated([odd[s] for s in READ])
    full = steps[3][0]
    rows = calibrated([full[s] for s in SCORE])
    # Two pure launches missed by every reading through two sweeps.
    twin = (r.X - 2 * r.Y) / np.sqrt(5)
    pair = [r.Q @ (np.eye(2) + j * twin) @ r.Q.T / 2 for j in (1, -1)]
    data = dict(
        four_rows=read,
        inverse_inf=np.linalg.norm(np.linalg.inv(read), np.inf),
        twin_350=np.array([np.trace(odd["350"] @ x).real for x in pair]),
        timeout_min_singular=np.linalg.svd(calibrated(tail), compute_uv=False)[-1],
        min_blank_even_or_timeout=np.min(
            (r.S @ np.concatenate([list(even.values()), tail]) @ r.S).real
        ),
        separating_vector=SEPARATE[field],
        min_normalized_projection=np.min(early[:, 1:] @ SEPARATE[field] / early[:, 0]),
        score_rows=rows,
    )
    return data, rows


def clean(data):
    if isinstance(data, dict):
        return {k: clean(v) for k, v in data.items()}
    if isinstance(data, (float, np.floating, np.ndarray)):
        return np.asarray(data).round(13).tolist()
    return data


def report():
    key, homes = r.v.find(r.md.GROUP)
    fields, blocks = {}, []
    for field in (0, -1):
        fields[str(field)], block = panel(key, field)
        blocks.append(block)
    system = np.hstack(blocks).T
    weights = np.linalg.solve(system, [1, 0, 0, 0] * 2)
    assert 0 < weights.min() <= weights.max() < 400
    return clean(
        dict(
            group=r.md.GROUP,
            manifest_sha256=r.v.o.ci.g.PIN,
            orders_sha256=r.v.o.PIN,
            readers=homes[list(SITES)].tolist(),
            inversion=list(READ),
            fields=fields,
            scored=list(SCORE),
            accept=weights / 400,
            normalized_weight_sum=weights.sum(),
            inverse_inf=np.linalg.norm(np.linalg.inv(system), np.inf),
        )
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
