"""Weigh a three-contact launch at one seam from two banks of local means."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from math import lcm
from pathlib import Path

import numpy as np

from ....row_04.equal_visit import acquire as src

HERE = Path(__file__).resolve().parent
OW = HERE.parents[2]
ROOT = OW.parents[3]
LDC = ROOT.parent / "large-defect-collider" / "docs/LSS/data"
REV = "a07abbb66aa328312ca15a5554ca4a7b1ef07eb2"
PINS = {
    "localCopies": (
        "local_copies",
        "d8a690bf012f555dc2d793f616f591a601c22262406ed9573ccd6cb469d70e21",
    ),
    "selection": (
        "selection_free",
        "e78f2562f817c8508e14e8044fe180ac137e310732cc6d4e73eab5d3e254f983",
    ),
}
UNIT = 10**13
ERROR = 10  # Total absolute error in units of 10^-13 per reported mean or kick.
WORDS = tuple(product((0, 1), repeat=3))
AGES = (0, 150)


def preparations(collider=False):
    records = {}
    for key, (folder, pin) in PINS.items():
        path = OW / "row_04" / folder / "result.json"
        assert src.digest(path) == pin
        records[key] = json.loads(path.read_bytes())
    if collider:
        name = "observer-readings/free-tests.json"
        path = LDC / name
        assert (
            src.digest(path)
            == json.loads((LDC / "receipts.json").read_bytes())["files"][name]
        )
        data = json.loads(path.read_bytes())
        # The reference comparison used REV (44 receipts). Later catalogues
        # append unrelated studies. Check the actual two files and their URLs.
        revision = data["revision"]
        assert not data["archived"] and len(revision) == 40
        assert all(c in "0123456789abcdef" for c in revision)
        for key, (folder, pin) in PINS.items():
            assert data[key] == records[key]
            assert data["inputs"][key] == {
                "file": "result.json",
                "sha256": pin,
                "url": "https://github.com/FloatingPragma/observer-patch-holography/tree/"
                f"{revision}/model/candidate_laws/reciprocal_seam/openwave/row_04/{folder}",
            }
    return records["localCopies"], records["selection"]


def round_ratio(n, d):
    return (2 * n + d) // (2 * d)


def receive(curl, corners, receiver, emitters, end):
    """Integer recurrence for a row of the symmetric response at every lag.

    D K/9 is integral for K = C A^-1 C^T. The scaled row at t=1 is
    -D K/9 times the receiving unit vector. Time zero is silent.
    """
    den = 3 * lcm(*corners)
    weight = [2 * den // (3 * k) for k in corners]
    c = np.asarray(curl, dtype=np.int64)
    b = (c * weight) @ c.T
    links = [[(int(j), int(row[j])) for j in np.flatnonzero(row)] for row in b]
    before = [0] * len(c)
    now = [-int(v) for v in b[receiver]]
    divisor = den
    kick = [0]
    signals = []
    for _ in range(end + 1):
        kick.append(round_ratio(54 * now[receiver] * UNIT, divisor))
        values = [3 * now[j] for j in emitters]
        signals.append(
            [
                round_ratio(
                    UNIT * sum(x for x, flag in zip(values, w) if flag), divisor
                )
                for w in WORDS
            ]
        )
        before, now = (
            now,
            [
                2 * den * u - den**2 * v - sum(k * now[j] for j, k in row)
                for u, v, row in zip(now, before, links, strict=True)
            ],
        )
        divisor *= den
    return np.array(kick), np.array(signals)


def response(kick, slots):
    lag = np.subtract.outer(slots, slots)
    return np.sign(lag) * np.asarray(kick)[abs(lag)]


def calibration(matrix):
    """Bound inverse and approximation errors in maximum row-sum norm."""
    r = np.asarray(matrix, dtype=object)
    n = len(r)
    assert np.array_equal(r, -r.T)
    scale = 10**13
    proposal = np.linalg.inv(np.asarray(r, dtype=float) / UNIT)
    b = np.rint(proposal * scale).astype(np.int64).astype(object)
    norm = max(abs(b).sum(axis=1))
    remainder = np.eye(n, dtype=object) * scale * UNIT - b @ r
    defect = F(max(abs(remainder).sum(axis=1)) + norm * n * ERROR, scale * UNIT)
    assert defect < F(1, 1000)
    inverse = F(norm, scale) / (1 - defect)
    assert inverse < 346
    return r, proposal, b, scale, inverse, defect


def inclusive(matrix, products):
    """No source reports. Only pairs of readings at the receiving station."""
    r, _, b, scale, inverse, defect = calibration(matrix)
    p = np.asarray(products, dtype=object)
    assert p.shape == r.shape
    value = F(-int((b * p).sum()), 2 * scale * UNIT)
    err = len(r) * inverse * (defect * max(abs(p).flat) + ERROR) / (2 * UNIT)
    return value, err


def weights(matrix, first, second):
    """Record-only inversion. All error checks after proposing the inverse
    and pulse weights are exact integer or rational operations.
    """
    r, proposal, _, _, inverse, _ = calibration(matrix)
    n = len(r)
    out = []
    for h, g in zip(first, second, strict=True):
        y, z = np.asarray(h, dtype=object), np.asarray(g, dtype=object)
        a = np.rint(proposal @ np.asarray(h, float)).astype(np.int64).astype(object)
        residual = max(abs(UNIT * y - r @ a)) + ERROR * (UNIT + sum(abs(a)))
        dx = inverse * F(residual, UNIT**2)
        err = (
            n * dx * F(max(abs(z)) + ERROR, UNIT) + F(sum(abs(a)) * ERROR, UNIT**2)
        ) / 2
        out.append((F(-(a @ z), 2 * UNIT**2), err))
    return out


def opening(curl, corners, emitters):
    # Weight calculated only from the signed deposit on faces at launch.
    face = np.asarray(curl, dtype=int)[emitters]
    return [
        sum(F(int(v) ** 2, 18 * k) for v, k in zip(w @ face, corners, strict=True))
        for w in WORDS
    ]


def groups(history, prices):
    # Two disjoint partitions of the complete set of source flags.
    groups = [
        [i for i, w in enumerate(WORDS) if (w[0] == w[2]) == same]
        for same in (True, False)
    ]
    assert [sum(prices[i] for i in g) for g in groups] == [sum(prices) / 2] * 2
    mean, square = [], []
    for g in groups:
        vals = history[:, g].astype(object)
        mean.append(vals.sum(axis=1))
        square.append((vals * vals).sum(axis=1))
    assert max(abs(mean[0] - mean[1])) <= 4  # Quantization after adding each word.
    return [
        dict(
            count=i,
            common_mean=float(F(mean[0][i], 4 * UNIT)),
            second_moment_difference=float(F(square[0][i] - square[1][i], 4 * UNIT**2)),
        )
        for i in (0, 28, 58)
    ]


def run(mounted=False, collider=False):
    local, selection = preparations(collider)
    src.check_operations()
    t, c, area, _, strict, sha = src.chart(1, mounted)
    for d in local, selection:
        assert d["release"] == src.native.RELEASE
        assert d["manifest_sha256"] == src.PINS[0] and d["archive_sha256"] == sha
    contacts = list(map(tuple, selection["contacts"]))
    assert sorted(strict) == contacts and set(strict.values()) == {1}
    assert (
        local["receiver"] == [52, 56]
        and local["previous_sha256"] == PINS["selection"][1]
    )
    assert local["guards"] == [0, 2, 4, 5, 6, 7, 8, 9, 12]
    slots = local["slots"]
    assert len(slots) == 2 * (t.faces - 1) == 52
    corners = np.rint(6 * area).astype(int).tolist()
    assert np.array_equal(np.array(corners) / 6, area)
    edges = [t.seams.index(k) for k in contacts]
    site = t.seams.index(tuple(local["receiver"]))
    kick, traces = receive(
        c.toarray(), corners, site, edges, max(AGES) + max(slots) + 1
    )
    matrix = response(kick, slots)
    banks = []
    for age in AGES:
        first, second = [traces[np.array(slots) + age + k].T for k in (0, 1)]
        out = weights(matrix, first, second)
        stopped = weights(matrix, first, first)
        assert all(abs(x) <= e for x, e in stopped)
        price = opening(c.toarray(), corners, edges)
        bound = F(2, 10**8)
        assert all(
            abs(x - p) <= err and err + F(1, 2 * 10**9) < bound
            for (x, err), p in zip(out, price, strict=True)
        )
        assert min(b - a for a, b in zip(sorted(price), sorted(price)[1:])) > 2 * bound
        banks.append(
            dict(
                age=age,
                means=[first.tolist(), second.tolist()],
                inferred=[round(float(x), 9) for x, _ in out],
                stop_maximum=round(float(max(abs(x) for x, _ in stopped)), 9),
            )
        )
    assert slots[1] == 28
    # Fresh pairs spanning both windows. For this conditional displacement
    # family all within-word covariance changes vanish on blank subtraction.
    first, second = np.asarray(banks[0]["means"], dtype=object)
    products = round_ratio(second.T @ first, 8 * UNIT)
    observed, err = inclusive(matrix, products)
    assert abs(observed - sum(price) / 8) <= err and err + F(1, 2 * 10**9) < F(1, 10**5)
    gap = int(min(np.diff(np.sort(traces[28]))))
    assert gap > 14 * UNIT // 1000
    return dict(
        release=local["release"],
        run="level1",
        seed=2026120113,
        manifest_sha256=local["manifest_sha256"],
        archive_sha256=sha,
        catalogue_revision=REV,
        inputs={k: v[1] for k, v in PINS.items()},
        contacts=contacts,
        receiver=local["receiver"],
        guards=local["guards"],
        words=["".join(map(str, w)) for w in WORDS],
        unit=UNIT,
        absolute_error=ERROR / UNIT,
        slots=slots,
        kicks=kick[: max(slots) + 1].tolist(),
        banks=banks,
        opening=[str(x) for x in price],
        per_attempt=str(sum(price) / 8),
        inclusive=dict(
            products=products.tolist(), work=round(float(observed), 9), resolution=1e-5
        ),
        resolution=float(bound),
        minimum_gap_at_28=gap / UNIT,
        groups=groups(traces, price),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--collider", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = json.dumps(run(args.archive, args.collider), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(data)
    assert path.read_text() == data
    print(
        "Checked both eight-word banks, their work intervals and the stopped control."
    )
