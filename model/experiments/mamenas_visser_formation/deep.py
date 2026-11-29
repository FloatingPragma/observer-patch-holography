"""Longer small-screen formation runs with eight fresh SWAP shots per bank."""

import argparse
import json
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import carrier
from .reference import BASE, EFFECT, X, Y, operators, word

SWEEPS = 16


def schedule(board):
    seq = []
    offset = 0
    owners = 12 * np.arange(board.cells)
    for p, q in carrier.CELL_SEAMS:
        ids = np.arange(offset, offset + board.cells)
        seq.append([(p, q, owners + p, owners + q, ids)])
        offset += board.cells
    ext = np.asarray(board.external)
    local = (ext[:, 0] % 12) * 12 + (ext[:, 1] % 12)
    groups = []
    for pair in np.unique(local):
        ids = np.flatnonzero(local == pair)
        p, q = divmod(int(pair), 12)
        groups.append((p, q, ext[ids, 0], ext[ids, 1], offset + ids))
    seq.append(groups)
    return seq, offset + len(ext)


def random_preparation(level, cells, arm):
    """Independent unitary-invariant pure-state sources with a local comparison stock."""
    rng = np.random.default_rng(BASE + 200 + level)
    n = 12 * cells
    z = rng.normal(size=(n, 6)) + 1j * rng.normal(size=(n, 6))
    z /= np.linalg.norm(z, axis=1)[:, None]
    fixed_click = 1 - abs(z[:, 0]) ** 2 - abs(z[:, 3]) ** 2
    fixed_readers = rng.random((2, n)) < fixed_click
    prob_one = (abs(z[:, 3:]) ** 2).sum(axis=1)
    sector = (rng.random(n) < prob_one).astype(int)
    axis = z.copy()
    axis[sector == 1, :3] = 0
    axis[sector == 0, 3:] = 0
    axis /= np.linalg.norm(axis, axis=1)[:, None]
    reference = np.einsum("ni,nj->nij", axis, axis.conj())
    rho = reference.copy()
    initial_banks = np.empty((cells, 6), np.uint8)
    for p in range(0, 12, 2):
        a, b = 12 * np.arange(cells) + p, 12 * np.arange(cells) + p + 1
        overlap = abs(np.einsum("ni,ni->n", z[a].conj(), z[b])) ** 2
        signs = rng.random((cells, 8)) < np.clip((1 - overlap) / 2, 0, 1)[:, None]
        initial_banks[:, p // 2] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
        counts = signs.sum(axis=1)
        if arm == "native":
            for m in np.unique(counts):
                chosen = counts == m
                ends = np.concatenate((a[chosen], b[chosen]))
                # The delivered unitary commutes with the recorded sector. This
                # is the same conditional output as turning the incoming stock first.
                rho[ends] = mv.channel(operators(p, p + 1, int(m), 8), rho[ends])
    effect = np.eye(6) - reference
    prob = np.einsum("nij,nji->n", rho, effect).real
    first_readers = rng.random((2, n)) < np.clip(prob, 0, 1)
    words = (sector.reshape(cells, 12) @ (1 << np.arange(12))).astype("<u2")
    extra = dict(
        source_amplitudes=z,
        first_matching_AB_minus_masks=initial_banks,
        fixed_axis_source_clicks=fixed_readers,
        local_reference_clicks_after_first_matching=first_readers,
    )
    return words, sector.reshape(cells, 12), rho, effect, extra


def run(folder, level, arm, random_source=False):
    board = carrier.federation(level)
    c = board.cells
    seq, contacts = schedule(board)
    rng = np.random.default_rng(BASE + 100 + level)
    words = np.array([word(BASE + level, i, 0) & 4095 for i in range(c)], dtype="<u2")
    if arm == "blank":
        words[:] = 0
    sectors = (words[:, None] >> np.arange(12)) & 1
    rho = np.where(sectors.reshape(-1, 1, 1), np.outer(Y, Y), np.outer(X, X)).astype(
        complex
    )
    extra = {}
    effect = None
    if random_source:
        words, sectors, rho, effect, extra = random_preparation(level, c, arm)
    raw = np.empty((SWEEPS, contacts), np.uint8)
    meters = np.zeros((SWEEPS, 2, c), "<u2")
    rates = []
    for sweep in range(SWEEPS):
        order = seq if sweep % 2 == 0 else [*reversed(seq[:-1]), seq[-1]]
        for grouping in order:
            for p, q, a, b, ids in grouping:
                overlap = np.einsum("nij,nji->n", rho[a], rho[b]).real
                signs = (
                    rng.random((len(a), 8)) < np.clip((1 - overlap) / 2, 0, 1)[:, None]
                )
                raw[sweep, ids] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
                counts = signs.sum(axis=1)
                if arm == "native":
                    for m in np.unique(counts):
                        if m:
                            selected = counts == m
                            ends = np.concatenate((a[selected], b[selected]))
                            rho[ends] = mv.channel(
                                operators(p, q, int(m), 8), rho[ends]
                            )
        if effect is None:
            projected = np.einsum("nij,ji->n", rho, EFFECT).real.reshape(c, 12)
        else:
            projected = np.einsum("nij,nji->n", rho, effect).real.reshape(c, 12)
        readings = rng.random((2, c, 12)) < np.clip(projected, 0, 1)
        meters[sweep] = readings @ (1 << np.arange(12))
        rates.append(
            [
                int(np.count_nonzero(readings[0])),
                int(np.count_nonzero(readings[1])),
                int(np.count_nonzero(readings[0] & readings[1])),
            ]
        )
    # Read the sector of each register after release, at the addressed port.
    retained = np.einsum("nij,ji->n", rho, mv.SECTORS[1]).real
    error = float(np.max(abs(retained - sectors.ravel())))
    if error > 2e-12:
        raise ArithmeticError("Lost sector record")
    if arm != "native" and np.any(meters):
        raise ArithmeticError("Unexpected control response")
    family = "haar" if random_source else "deep"
    file = folder / f"L{level}.{family}.{arm}.npz"
    with file.open("xb") as f:
        np.savez_compressed(
            f, words=words, AB_minus_masks=raw, polarization_click_words=meters, **extra
        )
    summary = dict(
        arm=arm,
        file=file.name,
        level=level,
        sweeps=SWEEPS,
        cells=c,
        ports=12 * c,
        contacts_per_sweep=contacts,
        shots_per_bank=8,
        AB_minus=int(np.unpackbits(raw).sum()),
        clicks_A_B_both_by_sweep=rates,
        max_final_sector_probability_error=error,
    )
    if random_source:
        summary.update(
            source="independent complex Haar-pure preparation at each port",
            first_sector_one_records=int(sectors.sum()),
            source_fixed_axis_clicks_AB=extra["fixed_axis_source_clicks"]
            .sum(axis=1)
            .tolist(),
            first_local_reference_clicks_AB=extra[
                "local_reference_clicks_after_first_matching"
            ]
            .sum(axis=1)
            .tolist(),
        )
    return summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("--haar", action="store_true")
    args = ap.parse_args()
    arms = ("native", "pinch") if args.haar else ("native", "pinch", "blank")
    rows = [run(args.folder, level, a, args.haar) for level in (0, 2) for a in arms]
    name = "haar.json" if args.haar else "deep.json"
    (args.folder / name).write_text(json.dumps(rows, indent=2) + "\n")
    print([(r["level"], r["arm"], r["clicks_A_B_both_by_sweep"][-1]) for r in rows])
