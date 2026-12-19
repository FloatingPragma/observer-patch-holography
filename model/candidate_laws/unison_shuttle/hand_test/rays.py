"""Positive detector rows at the start of each matched hand's free sequence."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...unison_weave.law import PLUS, TEST
from ..balance_test import clock, pairs
from ..balance_test.delivery import ROOTS, open_copy

HERE = Path(__file__).parent
SCALE = 2**36


def pullback(d, turns):
    row = TEST[d["j"] % 2].conj()[:, None, :]
    for label in range(len(turns), 0, -1):
        ix = np.flatnonzero((d["first"] <= label) & (label <= d["t"]))
        if ix.size:
            site = np.where(d["t"][ix] == label, d["j"][ix], d["i"][ix])
            row[ix] = row[ix] @ turns[label - 1, site] @ pairs.law.STEP
    return row[:, 0]


def frame(r):
    x = np.rint(SCALE * r.real).astype(np.int64).astype(object)
    y = np.rint(SCALE * r.imag).astype(np.int64).astype(object)
    A = x.T @ x + y.T @ y
    B = x.T @ y - y.T @ x
    den = len(r) * SCALE**2
    quant = (A.astype(float) + 1j * B.astype(float)) / den
    F = r.conj().T @ r / len(r)
    eig = np.linalg.eigvalsh(F)
    assert np.max(abs(eig - np.linalg.eigvalsh(quant))) < 1e-10
    return dict(n=len(r), eigenvalues=eig.tolist(), real=A.tolist(), imag=B.tolist())


def measure(root, seed):
    info, tape, hands, manifest = open_copy(root, 1279)
    pin = json.loads((clock.HERE / "records.json").read_bytes())["histories"][seed]
    assert manifest == pin["manifest"]
    aux = {}
    d, _ = pairs.forecasts(info, tape, reference=aux)
    r = pullback(d, aux["turns"])
    data = clock.load(seed)
    for key in ("i", "j", "t", "q", "first"):
        np.testing.assert_array_equal(d[key], data[key])
    errors = [np.max(abs(abs(r @ PLUS) ** 2 - data["p"][:, 0]))]
    for block in (r[:, :3], r[:, 3:]):
        errors.append(np.max(abs(np.sum(abs(block) ** 2, axis=1) - 0.5)))
    assert max(errors) < 1e-10
    panels = {
        name: frame(r[d["q"] == q])
        for name, q in (("single", 0), ("positive", 1), ("negative", -1))
    }
    sign = hands[d["t"] - 1, d["j"]]
    np.testing.assert_array_equal(sign, data["sign"])
    assert np.all(abs(sign) == 1)
    for name, q in (("single", 0), ("positive", 1), ("negative", -1)):
        panels[name]["plus"] = int(np.count_nonzero((sign == 1) & (d["q"] == q)))
    return dict(manifest=manifest, max_errors=list(map(float, errors)), **panels)


def run(roots):
    histories = {}
    for seed, root in zip(ROOTS, roots, strict=True):
        result = measure(root, seed)
        histories[seed] = result
        print(
            seed,
            [
                (result[k]["n"], result[k]["plus"], result[k]["eigenvalues"][0])
                for k in ("single", "positive", "negative")
            ],
            file=sys.stderr,
            flush=True,
        )
    return dict(
        plan=sha256((HERE / "RAYS_PLAN.md").read_bytes()).hexdigest(),
        records=sha256((clock.HERE / "records.json").read_bytes()).hexdigest(),
        scale=SCALE,
        histories=histories,
    )


if __name__ == "__main__":
    print(json.dumps(run(list(map(Path, sys.argv[1:]))), indent=1, allow_nan=False))
