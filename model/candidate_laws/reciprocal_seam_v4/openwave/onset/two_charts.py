"""Count agreement at two colour settings, without fixing a transfer probability."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...source import check_chart

UNIT = 10**9
BASIS = np.eye(3)
FOURIER = np.exp(2j * np.pi * np.outer(np.arange(3), np.arange(3)) / 3) / np.sqrt(3)
CHARTS = (np.eye(9), np.kron(FOURIER, FOURIER))
SWAP = np.eye(9).reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
TESTS = tuple((b, i, i) for b in (0, 1) for i in range(3)) + (
    (0, 0, 1),
    (0, 0, 2),
    (1, 0, 1),
)


def native(edges, k):
    # Include the spectator and both electric waits. Input coordinates are
    # ordered by the endpoints of the active link, even for the 16 to 12 link.
    block = np.zeros((9, 9), complex)
    a, b = edges[k]
    for i, j in product(range(3), repeat=2):
        lab = dict.fromkeys((0, 16, 12), 1)
        lab[a], lab[b] = i + 1, j + 1
        sec = Sector(edges, lab, (-1, -2))
        v = expm(-1j * sec._generator(sec.layers[k])) @ sec.launch()
        for u, word in zip(v, sec.words, strict=True):
            out = dict(zip(sec.owners, word, strict=True))
            block[3 * (out[a] - 1) + out[b] - 1, 3 * i + j] += u
    assert np.linalg.norm(block.conj().T @ block - np.eye(9)) < 1e-11
    return block


def rates(channel):
    rows = []
    for setting, i, j in TESTS:
        b = CHARTS[setting]
        p = sum(abs(b.conj().T @ (a @ b[:, 3 * i + j])) ** 2 for a in channel)
        assert abs(sum(p) - 1) < 1e-11
        ordered = p[3 * i + j]
        reversed_order = p[3 * j + i] if i != j else 0
        rows.append([ordered, reversed_order, 1 - ordered - reversed_order])
    return np.array(rows)


def control():
    # Give just one odd vector a different sign.
    y = (np.eye(9)[1] - np.eye(9)[3]) / np.sqrt(2)
    return np.eye(9) - 2 * np.outer(y, y)


def omissions():
    v = np.column_stack([CHARTS[b][:, 3 * i + j] for b, i, j in TESTS])
    for y in np.linalg.inv(v).conj():
        z = y / np.linalg.norm(y)
        yield np.eye(9) - 2 * np.outer(z, z.conj())


def read():
    chart = check_chart(False)
    edges = tuple(tuple(x["edge"]) for x in chart["contacts"])
    assert edges == ((16, 12), (0, 16))
    operations = dict(
        A=[native(edges, 0)],
        B=[native(edges, 1)],
        hold=[np.eye(9)],
        whole=[SWAP],
        fair=[a / np.sqrt(2) for a in (np.eye(9), SWAP)],
        selective=[control()],
    )
    return dict(
        chart=chart,
        unit=UNIT,
        settings=[list(row) for row in TESTS],
        records={
            k: np.rint(UNIT * rates(v)).astype(int).tolist()
            for k, v in operations.items()
        },
        omitted_failure=[
            round(float(UNIT * rates([op])[i, 2])) for i, op in enumerate(omissions())
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    if not __debug__:
        cli.error("Enable assertions")
    path = Path(__file__).with_suffix(".json")
    out = read()
    if cli.parse_args().write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    assert json.loads(path.read_bytes()) == out
    print(path.name, "verified")
