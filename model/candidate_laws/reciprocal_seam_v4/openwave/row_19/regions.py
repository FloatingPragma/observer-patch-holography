"""Nested joins of six stock records with all one-contact settings held fixed."""

import argparse
from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np

from . import shared

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
SIZES = (3, 4, 5, 6)
ORDERS = (2, 3, 4)


def signs(n):
    # Binary slot zero gives a positive sign, first contact most significant.
    return 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n - 1, -1, -1)) & 1)


def preparations(banks):
    """Average all six mark choices at each low or high terminal setting."""
    marks = signs(6)
    base = np.prod(np.where(marks == 1, 0.75, 0.25), axis=1)
    bias = np.where(marks == 1, 1 / 3, -1.0)
    x = signs(6)
    law = np.array([base] + [base * bias[:, :k].prod(axis=1) for k in ORDERS])
    assert np.allclose(law.sum(axis=1), [1, 0, 0, 0])
    assert (abs(law[1:]) <= base).all()
    result = []
    for placement in ("low", "high"):
        table = np.ones((64, 64))
        for j, bank in enumerate(banks):
            rates = bank[placement]
            p, q = (rates[key][1][0] / UNIT for key in ("free", "marked"))
            prob = np.where(marks[:, j] == 1, p, q)
            table *= np.where(x[:, j] == 1, prob[:, None], 1 - prob[:, None])
        assert np.allclose(table.sum(axis=1), 1)
        result.append(law @ table)
    return np.array(result)


def reduce_rows(rows, n):
    return rows.reshape((*rows.shape[:-1], 2**n, -1)).sum(axis=-1)


def reports(by_arm, n):
    arms = reduce_rows(by_arm, n)
    base, *delta = arms.mean(axis=0)
    assert base.min() > 0.001 and (base >= abs(np.array(delta)) - 1e-15).all()
    scores = -np.log(base)
    plain = np.array(delta) @ scores
    tagged = np.mean([arm[1:] @ (-np.log(arm[0])) for arm in arms], axis=0)
    x = signs(n)
    # Exact uniform Walsh expansion of the terminal surprise.
    interaction = [
        float(scores @ x[:, :k].prod(1) / len(scores)) for k in range(2, n + 1, 2)
    ]
    triple = (x[:, :3].prod(1) * x[:, 3]) if n >= 4 else np.zeros(len(scores))
    return dict(
        receivers=n,
        smallest_rate=round(UNIT * min(base)),
        pooled=[round(UNIT * y) for y in plain],
        conditioned=[round(UNIT * y) for y in tagged],
        even_coefficients=[round(UNIT * y) for y in interaction],
        four_sign_derivative=round(UNIT * (delta[1] @ triple)),
    )


def read():
    raw = shared.OUT.read_bytes()
    record = json.loads(raw)
    assert record == shared.run() and record["unit"] == UNIT
    banks = [
        {key: shared.trial(edge, high) for high, key in enumerate(("low", "high"))}
        for edge in record["contacts"]
    ]
    by_arm = preparations(banks)
    full = [reports(by_arm, n) for n in SIZES]
    slopes = np.array([d["pooled"] for d in full[1:]]) / UNIT
    p, q = (banks[0]["low"][key][1][0] / UNIT for key in ("free", "marked"))
    r = (3 * p + q) / 2 - 1
    # Infer the common launch weight for every other record from one receiver.
    assert abs(r) > 0 and abs(r) < 1
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        contacts=record["contacts"],
        unit=UNIT,
        mark_at=1,
        read_at=2,
        orders=ORDERS,
        free_rate=round(UNIT * p),
        marked_rate=round(UNIT * q),
        log_weight=round(UNIT * log((1 + r) / (1 - r)) / 2),
        joins=full,
        inverse_rounded=np.rint(np.linalg.inv(slopes)).astype(int).tolist(),
        physical_radius=None,
        physical_mass=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    report = read()
    if cli.parse_args().write:
        OUT.write_text(json.dumps(report, indent=2) + "\n")
    assert json.loads(OUT.read_text()) == json.loads(json.dumps(report))
    print(report["joins"])
