"""Read conserved local polarization at every addressed site of four recorded formation runs."""

import argparse
import json
from pathlib import Path

import numpy as np

from experiment import BANK, HERE, ROOT, agreement, candidate, registrations, save
from formation import BASE, POP, USB, digest, federation, schedule, service

SEED = 19190406


def read(stocks, frames, rng):
    probabilities = agreement(stocks, stocks, frames)
    return rng.binomial(BANK, probabilities)


def shuffle_within_ports(sectors):
    shuffled = np.arange(len(sectors))
    for j in range(12):
        for s in (0, 1):
            at = np.flatnonzero((np.arange(len(sectors)) % 12 == j) & (sectors == s))
            if len(at) > 1:
                shuffled[at] = np.roll(at, 1)
    return shuffled


def panel(first, last, permutation):
    a = 4 * first / BANK - 1
    b = 4 * last / BANK - 1

    def match(x, y):
        c = float(np.mean((x - x.mean()) * (y - y.mean())))
        den = float(x.std() * y.std())
        return {"covariance": c, "correlation": c / den if den else None}

    return {
        "sites": len(a),
        "first_mean": float(a.mean()),
        "last_mean": float(b.mean()),
        "addressed": match(a, b),
        "permuted": match(a, b[permutation]),
    }


def replay(level, haar, frames, manifest):
    source = "haar" if haar else "deep"
    name = f"L{level}.{source}.native.npz"
    fname = USB / name
    source_hash = digest(fname)
    assert source_hash == manifest["files"][name]["sha256"]
    board = federation(level)
    c = board.cells
    n = board.n
    seq, _ = schedule(board)
    public = np.random.default_rng(BASE + 100 + level)
    lab = np.random.default_rng([SEED, level, int(haar)])
    with np.load(fname) as record:
        sectors = ((record["words"][:, None] >> np.arange(12)) & 1).ravel()
        ab = record["AB_minus_masks"]
        clicks = record["polarization_click_words"]
        if haar:
            z = record["source_amplitudes"].reshape(-1, 2, 3)
            axis = np.take_along_axis(z, sectors[:, None, None], axis=1).reshape(-1, 3)
            axis = axis / np.linalg.norm(axis, axis=1)[:, None]
            stocks = axis.copy()
            for j in range(0, 12, 2):
                aa = 12 * np.arange(c) + j
                bb = aa + 1
                service(
                    stocks,
                    sectors,
                    j,
                    j + 1,
                    aa,
                    bb,
                    POP[record["first_matching_AB_minus_masks"][:, j // 2]],
                )
        else:
            axis = np.zeros((n, 3), complex)
            axis[:, 0] = 1
            stocks = axis.copy()
    first = read(stocks, frames, lab)
    for sweep in range(16):
        order = seq if sweep % 2 == 0 else [*reversed(seq[:-1]), seq[-1]]
        for group in order:
            for j, k, aa, bb, ids in group:
                overlap = abs(
                    np.einsum("ni,ni->n", stocks[aa].conj(), stocks[bb])
                ) ** 2 * (sectors[aa] == sectors[bb])
                signs = (
                    public.random((len(aa), 8))
                    < np.clip((1 - overlap) / 2, 0, 1)[:, None]
                )
                np.testing.assert_array_equal(
                    np.packbits(signs, axis=1, bitorder="little")[:, 0], ab[sweep, ids]
                )
                service(stocks, sectors, j, k, aa, bb, signs.sum(axis=1))
        y = 1 - abs(np.einsum("ni,ni->n", axis.conj(), stocks)) ** 2
        polar = public.random((2, c, 12)) < np.clip(y.reshape(c, 12), 0, 1)
        np.testing.assert_array_equal(polar @ (1 << np.arange(12)), clicks[sweep])
    last = read(stocks, frames, lab)
    # Both readings are recorded before the source-amplitude audit below.
    initial_h = abs(np.sum(axis * axis, axis=1)) ** 2
    end_h = abs(np.sum(stocks * stocks, axis=1)) ** 2
    assert np.max(abs(end_h - initial_h)) < 2e-13
    if not haar:
        assert np.all(initial_h == 1)
    perm = shuffle_within_ports(sectors)
    x0 = 12 * np.arange(c)
    keep = (sectors[x0] == 0) & (sectors[x0 + 5] == 0)
    ends = [x0[keep], x0[keep] + 5]

    def candidate_product(counts):
        a, b = [4 * counts[i] / BANK - 1 for i in ends]
        return float((a * b).mean()) if len(a) else None

    return {
        "source_file": name,
        "sha256": source_hash,
        "cells": c,
        "sites": n,
        "existing_AB_marks_reproduced": ab.size * 8,
        "existing_polarization_clicks_reproduced": clicks.size * 12,
        "matched_sites": panel(first, last, perm),
        "all_sites_sector_first_matches_last_matches": np.stack(
            [sectors, first, last], axis=1
        ).tolist(),
        "audited_h_spatial_variance": float(initial_h.var()),
        "audited_h_mean": float(initial_h.mean()),
        "first_triplet_seam_05": {
            "cells": int(keep.sum()),
            "first_product": candidate_product(first),
            "last_product": candidate_product(last),
        },
    }


def run():
    frames, _, _ = registrations()
    mpath = USB / "manifest.json"
    manifest = json.loads(mpath.read_bytes())
    h = digest(mpath)
    assert (
        h
        == json.loads((HERE.parent.parent / "inputs.json").read_bytes())[
            "archive_manifest_sha256"
        ]
    )
    return {
        "design_sha256": digest(HERE / "FORMATION_DESIGN.md"),
        "archive_manifest_sha256": h,
        "law_sha256": digest(Path(candidate.__file__)),
        "formation_reference_sha256": digest(
            ROOT / "model/experiments/mamenas_visser_formation/reference.py"
        ),
        "seed": SEED,
        "epochs": ["registration", "sweep16"],
        "bank": BANK,
        "readings": [
            replay(level, source, frames, manifest)
            for level in (0, 2)
            for source in (False, True)
        ],
    }


if __name__ == "__main__":
    c = argparse.ArgumentParser(description=__doc__)
    c.add_argument("--write", action="store_true")
    result = run()
    save("formation-marker.json", result, c.parse_args().write)
    for p in result["readings"]:
        print(
            p["source_file"],
            p["existing_AB_marks_reproduced"],
            p["existing_polarization_clicks_reproduced"],
            p["matched_sites"],
        )
