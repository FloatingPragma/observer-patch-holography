"""An alternative reader. Use observer 0 and the chart positions, no private traces."""

from argparse import ArgumentParser
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..return_vote.frames import turns, opposite
from ..return_vote import instrument
from . import drive, run, read


@lru_cache(maxsize=1728)
def align(p, u, v):
    """The rotation and unordered pair are fixed before x."""
    return min((*sorted([g[u], g[v]]), g) for g in turns if g[p] == 0)


def ledger(books, sample, plans, code):
    for counts, doc in zip(sample, books, strict=True):
        common = {}
        for _, changes in doc["journal"]["0"]:
            for key, slot in changes:
                a, b = doc["slots"][slot]
                if a != b or tuple(key) in common:
                    raise ValueError("observer 0 found a conflict")
                i, s = code[tuple(map(tuple, a))]
                common[tuple(key)] = i if s > 0 else opposite[i]
        for corner, (home, p, q, x) in plans.items():
            pair = [
                tuple(k) for k, _ in doc["journal"][str(home)][1][1] if k[0] == corner
            ]
            a, b = pair
            u, v, g = align(common[p], common[a], common[b])
            counts.setdefault((u, v), [0] * 12)[g[common[x]]] += 1


def aggregate(root):
    code, _ = drive.calibration()
    rows = {}
    for size, seeds in run.SEEDS.items():
        dest = root / str(size)
        plans = run.setup(size)[-1]
        sample = [{} for _ in run.RETURNS]
        hashes = json.loads((dest / "manifest.json").read_bytes())
        for seed in seeds:
            raw = gzip.decompress((dest / f"{seed}.json.gz").read_bytes())
            if sha256(raw).hexdigest() != hashes[str(seed)]:
                raise ValueError("bad book")
            ledger(json.loads(raw), sample, plans, code)
        for n, counts in zip(run.RETURNS, sample, strict=True):
            rows[f"{size}/{n}"] = [
                [u, v, *line] for (u, v), line in sorted(counts.items())
            ]
    return rows


def real_grid():
    """Compute every probability directly on the real port contrasts."""
    gram = read.X @ read.X.T
    weights = (1 + gram[:, None]) * (1 + gram[None, :])
    weights /= weights.sum(axis=-1, keepdims=True)
    flipped = weights[:, :, list(opposite)]
    odd = (weights - flipped) / 2
    even = (weights + flipped) / 2 - 1 / 12
    column = odd + np.sqrt(5) * even
    one = expm(5 * (instrument.P - instrument.phi) * drive.D[0, :12, :12])
    probs = []
    for n in range(101):
        rev = column[:, :, list(opposite)]
        p = 1 / 12 + (column - rev) / 2 + (column + rev) / (2 * np.sqrt(5))
        check = read.forecast(n)[0][0]
        if np.max(abs(check - p)) > 1e-12:
            raise ValueError("actuator and spectral predictions differ")
        p[abs(p) < 1e-14] = 0.0
        probs.append(p)
        column = column @ one.T
    return np.array(probs)


def verify(compressed, published):
    grid = real_grid()
    if set(compressed) != {f"{s}/{n}" for s in run.SEEDS for n in run.RETURNS}:
        raise ValueError("wrong panel")
    for key, rows in compressed.items():
        size, appointment = key.split("/")
        panel = published[size]["panels"][appointment]
        counts = np.zeros((12, 12, 12), dtype=int)
        for u, v, *items in rows:
            counts[u, v] = items
        if counts.sum() != 12 * len(run.SEEDS[int(size)]) or counts.min() < 0:
            raise ValueError("count mismatch")
        keep = counts > 0
        with np.errstate(divide="ignore"):
            ll = np.log(grid[:, keep]) @ counts[keep]
        first, second = np.argsort(-ll)[:2]
        saved = panel["estimate"]
        assert first == saved["best"] and second == saved["second"]
        assert abs(ll[first] - ll[second] - saved["advantage"]) < 1e-7
        assert (
            np.nonzero(ll[first] - ll <= np.log(1e5))[0].tolist() == saved["retained"]
        )
        witness = read.witnesses(*read.forecast(int(appointment)))[0]
        assert abs(np.sum(witness * counts) - panel["log_product"]) < 1e-7


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    rows = aggregate(opt.root)
    verify(rows, json.loads(Path(__file__).with_name("measured.json").read_bytes()))
    print(json.dumps(rows, sort_keys=True))
