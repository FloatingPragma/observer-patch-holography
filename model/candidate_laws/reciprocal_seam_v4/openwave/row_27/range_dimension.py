"""Dimension tests from four preparations. Only existing numerical receipts enter."""

from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import sqrt
from pathlib import Path

import numpy as np

FILE = Path(__file__).with_suffix(".json")
NAMES = ("plus", "phase", "twinA", "twinB")


def terminal(arms, team, labels=NAMES):
    def row(s):
        return np.array(arms[s]["readers"][team])

    blank = 2 * row("diluted") - row("centre")
    block = np.array([row(s) - blank for s in labels])
    return np.linalg.svd(block, compute_uv=False)[-1]


def signs(obs, phase=True):
    a, b, c, _ = np.array([obs["single"][s] for s in NAMES]).T
    q, r = (2 * (b + c) - a) / 3, (c - b) / sqrt(3)
    block = np.outer(a, q) + np.outer(q, a) - 2 * np.outer(r, r)
    if phase:
        # Six permutations in lexicographic order. No ordered phase reading.
        for i, j in combinations_with_replacement(range(4), 2):
            sums = obs["collisions"][NAMES[i] + "_" + NAMES[j]]["two_sign_sum"]
            block[i, j] -= np.dot([1, -1, -1, 1, 1, -1], sums) / 6
            block[j, i] = block[i, j]
    return block


def geometry(c):
    self = c.diagonal()
    assert self.min() > 0
    return c / np.sqrt(np.outer(self, self))


def gram(d):
    return (d[0, 1:, None] + d[None, 0, 1:] - d[1:, 1:]) / 2


def report():
    src = FILE.parents[1] / "row_26"
    files = (
        src / "response_ranges.json",
        src / "neutral_collision.json",
        FILE.with_name("conformal_echo.json"),
    )
    hashes = {f.name: sha256(f.read_bytes()).hexdigest() for f in files}
    rates, swaps, surface = [json.loads(f.read_bytes()) for f in files]
    assert surface["source_sha256"] == hashes["response_ranges.json"]
    assert rates["group"] == swaps["group"] == surface["group"]
    assert (
        rates["manifest_sha256"]
        == swaps["manifest_sha256"]
        == surface["manifest_sha256"]
    )
    assert rates["homes"] == swaps["homes"]
    panels = [rates["fields"][f]["arms"] for f in ("0", "-1")]
    raw = [[terminal(a, j) for j in (0, 1)] for a in panels]
    control = ("minus", "centre", "plus", "phase")
    null = max(terminal(a, j, control) for a in panels for j in (0, 1))
    c = signs(swaps)
    h = geometry(c)
    d = np.zeros_like(c)
    for i in range(4):
        for j in range(i + 1, 4):
            row = surface["settings"][NAMES[i] + "_" + NAMES[j]]
            assert abs(row["collision"] - h[i, j]) < 1e-9
            d[i, j] = d[j, i] = 1 / row["field"] - 1
    g = gram(d)
    return dict(
        group=rates["group"],
        manifest_sha256=rates["manifest_sha256"],
        inputs_sha256=hashes,
        labels=list(NAMES),
        terminal_sigma4_fields_zero_minus_one=np.round(raw, 10).tolist(),
        control_labels=list(control),
        control_max_sigma4=round(float(null), 10),
        sign_eigenvalues=np.linalg.eigvalsh(c).round(10).tolist(),
        cosh_eigenvalues=np.linalg.eigvalsh(h).round(10).tolist(),
        cosh_determinant=round(float(np.linalg.det(h)), 10),
        response_minimum=round(float(1 / (1 + d.max())), 10),
        euclidean_gram_eigenvalues=np.linalg.eigvalsh(g).round(10).tolist(),
        euclidean_gram_determinant=round(float(np.linalg.det(g)), 10),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
