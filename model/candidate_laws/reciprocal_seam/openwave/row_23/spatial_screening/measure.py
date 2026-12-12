"""Acquire the complete ten-seam electric comparison. No spectral line selection."""

import argparse
from fractions import Fraction as F
from itertools import pairwise
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

from ..mobile_response import circuits as c
from ..mobile_response.drive import timer

HERE = Path(__file__).resolve().parent
RING = c.rim.TARGET
EXITS = {
    1: 1557806156,
    2: 1557806146,
    4: 1557804675,
    5: 1557804867,
    6: 1557804355,
    7: 1557806467,
    9: 1557806849,
}
ARMS = [*EXITS, 10]
MASK = np.arange(10) < np.array(ARMS)[:, None]
UNIT = 10**12


def gates(archive, write):
    edges = [(RING[j], v) for j, v in EXITS.items()] + [(RING[3], RING[8])]
    target = HERE / "gates.json"
    if archive:
        survey = c.rim.enroll(archive, edges)
        if write:
            with target.open("x") as out:
                json.dump(survey, out, indent=2)
                out.write("\n")
        assert survey == json.loads(target.read_bytes())
    data = json.loads(target.read_bytes())
    assert data["manifest_sha256"] == c.rim.MANIFEST
    assert [(x[0], x[1]) for x in data[c.WIRING_KEYS]] == edges
    assert all(row[4] > 0 for row in data[c.WIRING_KEYS])
    return c.digest(target)


def excursion(labels, field, j, undo=False):
    if j == 10:
        c.turn(labels, field, c.A, -1 if undo else 1)
    else:
        path = c.A + RING[1 : j + 1] + [EXITS[j]]
        c.work.shift(labels, field, path)
        c.work.shift(labels, field, path[-2::-1])


def read(wire, cut=32):
    receipt = c.inputs()
    labels, ref, _ = c.work.assemble(c.rim.load_chart(), 0, "colour")
    for j, v in EXITS.items():
        assert v not in labels
        labels[v] = 0
        ref[c.work.oriented((RING[j], v))[0]] = F()
    base = c.work.energy(ref)
    bank = {}
    for sign in (1, -1):
        ls, fs = labels.copy(), ref.copy()
        for t in range(cut + 1):
            n = t * sign
            if t == 0 and sign < 0:
                c.work.shift(ls, fs, [RING[0], RING[-1]])
                continue
            assert ls[RING[n % 10]] == 5
            for b in (-1, 0, 1):
                stock = ls.copy()
                field = c.driven(stock, fs, c.A, b) if b else fs.copy()
                val = c.work.energy(field)
                word = c.rim_word(field)
                w, r = divmod(n, 10)
                assert word == [3 * (w + int(i < r)) - b for i in range(10)]
                prices = [val - base]
                for j in ARMS:
                    expected = stock.copy()
                    path = c.RING
                    if j != 10:
                        expected[EXITS[j]], expected[c.A[0]] = 1, 0
                        path = c.A + RING[1 : j + 1] + [EXITS[j]]
                    required = field.copy()
                    for edge in pairwise(path):
                        e, orientation = c.work.oriented(edge)
                        required[e] -= orientation
                    original = field.copy()
                    excursion(stock, field, j)
                    assert stock == expected and field == required
                    assert c.rim_word(field) == [
                        x - int(i < j) for i, x in enumerate(word)
                    ]
                    prices.append(c.work.energy(field) - val)
                    excursion(stock, field, j, True)
                    assert stock == ls and field == original
                bank[b, n] = (word, prices)
            c.work.shift(ls, fs, [RING[n % 10], RING[(n + sign) % 10]])
    rows = []
    for (b, n), (word, prices) in sorted(bank.items()):
        values = [18 * (x - y) for x, y in zip(prices, bank[b, 0][1])]
        assert all(v.denominator == 1 for v in values)
        w, r = divmod(n, 10)
        assert values[1:] == [-6 * (w * j + min(r, j)) for j in ARMS]
        rows.append([b, n, word, [int(x) for x in values]])
    return receipt | dict(
        extra_gates_sha256=wire,
        arms=ARMS,
        price_offsets=[[b, *map(str, bank[b, 0][1])] for b in (-1, 0, 1)],
        bias_n_word_relative_prices_x18=rows,
    )


def drive(rows, b, cut, spacing, dose):
    selected = [r for r in rows if r[0] == b and abs(r[1]) <= cut]
    words = np.array([x[2] for x in selected])
    prices = np.array([x[3] for x in selected]).T / 18

    def system(diag):
        return eigh_tridiagonal(diag, np.full(2 * cut, -0.5), lapack_driver="stev")

    ev, U = system(prices[0])
    shifts = [system(prices[0] + diff) for diff in prices[1:]]
    v = np.stack([s[0] - ev[0] for s in shifts])
    rot = np.stack([s[1].T @ U for s in shifts]).astype(complex)
    ev -= ev[0]
    state = np.zeros((len(ARMS), len(ev), 1), complex)
    state[:, 0] = 1
    ticks = []
    for k in reversed(range(round(64 / spacing))):
        hits, width = timer(spacing / dose * math.exp(-0.2 * spacing * (k + 0.5)))
        ticks.append(hits)
        free = np.exp(-0.5j * (spacing - width) * ev)[:, None]
        pulse = np.exp(-1j * width * v)[:, :, None]
        state = free * (rot.transpose(0, 2, 1) @ (pulse * (rot @ (free * state))))
    p = abs((U @ state)[:, :, 0]) ** 2
    np.testing.assert_allclose(p.sum(axis=1), 1, atol=2e-11, rtol=0)
    p /= p.sum(axis=1)[:, None]
    blank = U[:, 0] ** 2
    mobile = p @ words

    def readings(a):
        return np.rint(a * UNIT).astype(np.int64).tolist()

    # Independent final lottery between two actual basis words, no extra exposure.
    def terminal(probs):
        return np.array(
            [
                pr @ ((1 - 1 / dose) * words + (words - mask.astype(int)) / dose)
                for pr, mask in zip(probs, MASK, strict=True)
            ]
        )

    return dict(
        bias=b,
        cut=cut,
        step=spacing,
        denominator=dose,
        zero_drive=readings(blank @ words),
        winding_counts=readings(blank),
        mobile=readings(mobile),
        with_write=readings(terminal(p)),
        frozen=readings(terminal([blank] * len(ARMS))),
    ), ticks


def collect(archive, write):
    data = read(gates(archive, write))
    clocks = {}
    histories = []
    for b in (-1, 0, 1):
        for cut in (24, 32):
            for step in (0.25, 0.125):
                for dose in (2000, 4000):
                    run, ticks = drive(
                        data["bias_n_word_relative_prices_x18"], b, cut, step, dose
                    )
                    histories.append(run)
                    assert ticks == clocks.setdefault(f"{step}/{dose}", ticks)
    return data | dict(clocks=clocks, scale=UNIT, histories=histories)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = collect(args.archive, args.write)
    path = HERE / "records.json"
    if args.write:
        with path.open("x") as out:
            out.write(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        saved = json.loads(path.read_bytes())
        for a, b in zip(saved["histories"], data["histories"], strict=True):
            for key in (
                "zero_drive",
                "winding_counts",
                "mobile",
                "with_write",
                "frozen",
            ):
                np.testing.assert_allclose(a.pop(key), b.pop(key), atol=10, rtol=0)
        assert saved == data
        print(
            "Extra enrolments, reversible writes, clocks and signed readings verified."
        )
