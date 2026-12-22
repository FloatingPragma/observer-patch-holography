"""Read delayed signals at the nine interior ports of cells with a uniform recorded word."""

import argparse
import json
from pathlib import Path

import numpy as np
from .geometry import check_receipt
from .summarize import LEVELS

COLUMNS = (
    "cells",
    "interior_ports",
    "interior_A",
    "interior_B",
    "interior_both",
    "cells_with_an_interior_coincidence",
    "first_internal_coincidences",
)
COUNTS = np.array([i.bit_count() for i in range(4096)], dtype=np.uint8)


def masks(data):
    packed = (
        data[:, 0].astype(np.uint32)
        | (data[:, 1].astype(np.uint32) << 8)
        | (data[:, 2].astype(np.uint32) << 16)
    )
    return packed & 4095, packed >> 12


def census(folder, level):
    n = 20 * 4**level
    first = np.memmap(
        folder / f"L{level}.internal",
        mode="r",
        dtype=[("word", "<u2"), ("minus", "<u4"), ("labs", "u1", 3)],
    )
    second = np.memmap(
        folder / f"L{level}.internal2",
        mode="r",
        dtype=[("minus", "<u4"), ("labs", "u1", 3)],
    )
    ext = np.memmap(folder / f"L{level}.external", mode="r", dtype="u1", shape=(n, 3))
    gate = np.memmap(folder / f"L{level}.gates", mode="r", dtype="u1", shape=(n, 3))
    out = np.zeros((2, 4, len(COLUMNS)), dtype=np.int64)
    examples = {}
    for start in range(0, n, 1 << 20):
        words = first["word"][start : start + (1 << 20)]
        ids = start + np.flatnonzero((words == 0) | (words == 4095))
        if not len(ids):
            continue
        polarity = (first["word"][ids] > 0).astype(int)
        active = np.count_nonzero(ext[ids] & 15, axis=1)
        first_a, first_b = masks(first["labs"][ids])
        if np.any(first_a | first_b | first["minus"][ids]):
            raise ArithmeticError(
                "A homogeneous cell responded before its first boundary booking"
            )
        a, b = masks(second["labs"][ids])
        if np.any((a | b | second["minus"][ids])[active == 0]):
            raise ArithmeticError(
                "A cell with no boundary turn produced a later response"
            )
        gateways = np.bitwise_or.reduce(1 << (gate[ids].astype(np.uint32) & 15), axis=1)
        interior = 4095 ^ gateways
        if np.any(COUNTS[interior] != 9):
            raise ArithmeticError("Wrong interior aperture")
        both = a & b & interior
        for p in range(2):
            for k in range(4):
                take = (polarity == p) & (active == k)
                cnt = int(take.sum())
                out[p, k] += [
                    cnt,
                    9 * cnt,
                    int(COUNTS[a[take] & interior[take]].sum()),
                    int(COUNTS[b[take] & interior[take]].sum()),
                    int(COUNTS[both[take]].sum()),
                    int(np.count_nonzero(both[take])),
                    int(COUNTS[(first_a & first_b)[take]].sum()),
                ]
                key = f"{p}:{k}"
                if key not in examples and np.any(take & (both > 0)):
                    i = int(np.flatnonzero(take & (both > 0))[0])
                    bit = int(both[i])
                    examples[key] = [int(ids[i]), (bit & -bit).bit_length() - 1]
    audit = json.loads((folder / f"L{level}.audit.json").read_text())
    for p, w in enumerate((0, 4095)):
        if out[p, :, 0].sum() != audit["labelled_word_counts"][w]:
            raise ArithmeticError("Incomplete homogeneous population")
    return dict(
        level=level,
        counts=out.tolist(),
        first_example_by_sector_and_active_gateways=examples,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    a = ap.parse_args()
    receipt = dict(
        schema="oph.mamenas_visser.uniform_cell_activation.v1",
        axes=[
            "uniform sector label (0,1)",
            "gateway ports with at least one first-sweep negative AB sign (0,1,2,3)",
        ],
        columns=list(COLUMNS),
        levels=[census(a.folder, level) for level in LEVELS],
    )
    check_receipt(a.folder / "activation.json", receipt)
