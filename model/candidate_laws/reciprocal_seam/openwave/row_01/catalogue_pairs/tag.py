"""Unobserved link marks on the two production material instruments."""

from hashlib import sha256
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.coupled.spin_test.native import (
    NUMERIC_OFFSET,
    PROBABILITIES,
    SPIN_SHAPE,
)

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "coupled"
WEAK = (4, 5)
WORDS = tuple(product(WEAK, repeat=2))
ZERO = (0,) * 7
TAG = (0, 0, 0, 0, 1, 0, 1)
WHOLE = tuple(4 * i for i in electric.CHARGE_THIRDS)
QUARTER = (0, 4, 4, 4, -3, -9, -12)
HALF = (0, 4, 4, 4, -6, -6, -12)


def sectors(keys):
    return tuple(keys.index(k) for k in keys)


def signature(q, bit, modulus=2):
    def shift(x, y):
        return q[y] - q[x], (bit[y] - bit[x]) % modulus

    def birth(before, i, k, shared):
        a, b = shift(before, i), shift(i, k)
        return (a[0] + b[0], (a[1] + b[1]) % modulus) if shared else (a, b)

    held = [shift(i, k) for i, k in WORDS]
    pair = [
        sectors([birth(before, i, k, shared) for i, k in WORDS])
        for shared in [True, False]
        for before in [0, 6]
    ]
    return tuple(x == (0, 0) for x in held), sectors(held), tuple(pair)


def reciprocal(bit):
    for a, b in product(range(7), repeat=2):
        for term in (*electric.repair_terms(a, b), electric.swap_term(a, b)):
            if bit[a] ^ bit[term.left] ^ bit[b] ^ bit[term.right]:
                return False
    return True


def census():
    required, _, pair = signature(WHOLE, ZERO)
    good = []
    agree = 0
    for tail in product([0, 1], repeat=6):
        bit = (0,) + tail
        if not reciprocal(bit):
            continue
        agree += 1
        held, _, branches = signature(HALF, bit)
        if held == required and branches == pair and bit[1] == bit[2] == bit[3]:
            good.append("".join(map(str, bit)))
    return dict(reciprocal=agree, matches=good)


def panels():
    raw = gzip.decompress((SOURCE / "tables.bin.gz").read_bytes())
    table = sha256(raw).hexdigest()
    assert table == "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
    names = json.loads((SOURCE / "table-contract.json").read_text())["analyzers"]
    assert len(names) == 24 and names[22:] == ["34_re", "34_im"]
    held = np.frombuffer(
        raw, dtype="<f8", count=PROBABILITIES, offset=NUMERIC_OFFSET
    ).reshape(120, 157, 24, 2)
    corr = np.frombuffer(
        raw, dtype="<f8", offset=NUMERIC_OFFSET + 8 * PROBABILITIES
    ).reshape(SPIN_SHAPE)
    # Stored entries are the original coherent effects, before link tracing.
    reported = held.copy()
    reported[:, :, 22:, :] = 0.5
    result = dict(held=(held, reported))
    for name in ("same", "different"):
        visible = corr.copy()
        visible[:, :, :2, :, :] = 0
        if name == "different":
            visible[:, :, :, :2, :] = 0
        result[name] = ((1 + corr) / 2, (1 + visible) / 2)
    return table, result


def report():
    archive = json.loads((HERE.parent / "port_quotient/archive.json").read_text())
    kernel = sha256((SOURCE / "coupled_run.cpp").read_bytes()).hexdigest()
    assert kernel == archive["kernel_sha256"]
    table, p = panels()
    answers = {}
    for name, (coherent, visible) in p.items():
        gap = np.abs(coherent - visible)
        answers[name] = dict(
            count=int(gap.size),
            half_changed=int((gap > 1e-12).sum()),
            max_gap=round(float(gap.max()), 10),
        )
    counts = archive["formed_idle"]
    same_axis = {x: [counts[i][i][0], counts[i][i][2]] for i, x in enumerate("XYZ")}
    return dict(
        release=archive["release"],
        run=archive["run"],
        manifest=archive["manifest_sha256"],
        kernel=kernel,
        table=table,
        idle_total_opposite=same_axis,
        controls=census(),
        half_trit=signature(HALF, TAG, 3),
        probabilities_per_orientation=answers,
        words=WORDS,
        signature_columns=[
            "held_zero",
            "held_sectors",
            "pair_sectors_shared_0_shared_D_distinct_0_distinct_D",
        ],
        cases={
            name: signature(q, b)
            for name, q, b in [
                ("whole", WHOLE, ZERO),
                ("quarter", QUARTER, ZERO),
                ("half", HALF, ZERO),
                ("half_tagged", HALF, TAG),
            ]
        },
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(report(), indent=2))
