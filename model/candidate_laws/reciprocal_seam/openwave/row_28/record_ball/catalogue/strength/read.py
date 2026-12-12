"""Same charged partners and field mode, two strengths of the closed circuit."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import acos, cos, exp, log, sqrt
from pathlib import Path
from struct import Struct

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source import (
    measure as source,
)
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast import (
    stock,
)

HERE = Path(__file__).resolve().parent
FACES = (38077, 38078)
C = 1360104230
ROW = 141938
DIGEST = "e30a603c705aab1731aa5c2ba3f7200b40bfb878dfa83ab5b134ec5531803c3c"
SAMPLE = bytes.fromhex(
    "268b115100000000 a5270200732a0200782a0200 020100 0a0301 "
    "010101ff01350505240000000300595e2a0d00df076f0401ffffffffffffffffffffffffffffffffffffffffffffff01 "
    "0080008080010180"
)


def extra(full):
    """Read one more owner in the order and format of the original sample."""
    stock.verify(full)
    data = {}
    raw = b""
    offset = 0
    for name, fmt in stock.FORMATS.items():
        row = Struct(fmt)
        if full:
            with (source.ARCHIVE / source.RUN / "material" / name).open(
                "rb", buffering=0
            ) as f:
                f.seek(ROW * row.size)
                raw += f.read(row.size)
        data[name] = row.unpack_from(SAMPLE, offset)
        offset += row.size
    assert sha256(SAMPLE).hexdigest() == DIGEST and (not full or raw == SAMPLE)
    base = stock.decode(json.loads((stock.HERE / "stock.json").read_bytes())["records"])
    _, b, _ = stock.ORDINALS[FACES]
    assert data["keys.u64"] == (C,) and data["neighbors.u32"][0] == b
    assert data["reverse.u8"][0] == 2 and base["neighbors.u32"][b][2] == ROW
    assert base["reverse.u8"][b][2] == 0
    assert (base["ports.u8"][b][2], data["ports.u8"][0]) == (8, 10)
    for words, electric, slot in [
        (base["rows.u8"][b], base["electric.i8"][b], 2),
        (data["rows.u8"], data["electric.i8"], 0),
    ]:
        assert words[47] == 1 and words[7] & (1 << slot)
        assert words[4 + slot] >> 4 == 0 and electric[slot] == 0
    assert data["rows.u8"][:3] == (1, 1, 1) and data["electric.i8"][5:7] == (1, 1)
    draw = stock.draw(b"reciprocal-seam-electric-stock", C, 0)
    colour = 1 + draw % 5
    assert draw < 255 and CHARGE_THIRDS[colour] == 1
    return colour


def replay(route, patch, colour, count):
    """Check all signed shifts and both prices above the reloaded blank."""
    a, b = route["formed"]
    edges = [(z[0], z[3]) for z in patch["taps"]]
    where = {v: (j, 1) for j, v in enumerate(edges)}
    where.update({v[::-1]: (j, -1) for j, v in enumerate(edges)})
    support = [F(k, 3) for k in route["drive"]]
    j, _ = where[b, C]
    assert patch["taps"][j][:6] == [b, 2, 8, C, 0, 10] and support[j] == 0
    # Spectator labels are test values. source.drive checks their coefficients individually.
    labels = {v: v % 7 for e in edges for v in e}
    labels.update({a: 4, b: 5, C: colour})
    e = list(patch["e"])

    def move(x, y):
        idx, sign = where[x, y]
        z = swap_term(labels[x], labels[y], sign * e[idx])
        labels[x], labels[y] = z.left, z.right
        e[idx] = sign * z.flux

    move(b, C)
    assert e[j] == 4 and labels[b] == colour and labels[C] == 5
    assert sum(x * k for x, k in zip(support, e, strict=True)) == -3
    word = [tuple(x) for x in route["bookings"]] * count
    assert all(C not in edge for edge in word)
    work = []
    for direction in (1, -1):
        old, reference = labels.copy(), e.copy()
        for x, y in word[::direction]:
            move(x, y)
        assert labels == old and e == [
            v - direction * count * x for v, x in zip(reference, support, strict=True)
        ]
        work.append(
            F(
                sum(u * u - v * v for u, v in zip(e, reference, strict=True)),
                2 * source.KAPPA,
            )
        )
        e[:] = reference
    return work


def clocks(p0, p1, work, c):
    """Each comparison uses the same work convention. The first uses no noise model."""
    v = 1 - 2 * p0
    diff = abs(float(work[0] - work[1]))
    if not (0 < 1 - 2 * p1 < v < 1 and diff > 0 and sum(work) > 0 and -1 < c < 1):
        raise ValueError("Need resolved visibility and the first cosine branch")
    return np.array(
        [
            acos((1 - 2 * p1) / v) / diff,
            -log(v) * sqrt(1 - c * c) / float(sum(work)),
            sqrt(1 - v * v),
        ]
    )


def common_loss(v, w, c):
    """Eliminate a common positive multiplier of the two visibilities."""
    if not (0 < v[1] < v[0] <= 1 and 0 < w[0] < w[1] and -1 < c < 1):
        raise ValueError("Need ordered, positive contrasts and increasing work sums")
    inv = log(v[0] / v[1]) / float(w[1] - w[0])
    return sqrt(1 - c * c) * inv, v[0] * exp(float(w[0]) * inv)


def rounded(x):
    return np.round(x, 12).tolist()


def record(full=False):
    colour = extra(full)
    pairs, patches, runs = source.source_data()
    i = next(i for i, x in enumerate(pairs) if tuple(x[:2]) == FACES)
    pair, patch = pairs[i], patches[i]
    assert source.sharp_copy(patch, stock.SEED, 0) == patch["e"]
    route = source.drive(patch, pair)
    assert len(route["bookings"]) == 28
    x, y, z = map(F, dict(runs[i]["shots"])[0][:3])
    c = (x + z) / (2 * y)
    lam = pair[2]
    assert (lam, pair[4:7], c) == (7, [6, 6, -3], F(11, 18))
    gap = sqrt(lam * (1 - lam / 36))
    trials = source.COPIES
    # Four sign probabilities on independent copies. All 99% count events at once.
    eps = sqrt(log(800) / (2 * trials))
    rows = []
    for m in (1, 2):
        work = replay(route, patch, colour, m)
        assert sum(work) == F(m * m * lam * 2, source.KAPPA)
        assert work[0] - work[1] == F(m, 3)
        v = exp(-m * m * lam * 2 / (source.KAPPA * gap))
        p0 = (1 - v) / 2
        p1 = (1 - v * cos(2 * m * float(x) / (3 * source.KAPPA))) / 2
        endpoints = [clocks(p0 - k * eps, p1 + k * eps, work, c) for k in (-1, 1)]
        lo, hi = np.min(endpoints, axis=0), np.max(endpoints, axis=0)
        rows.append(
            dict(
                turns=m,
                work=list(map(str, work)),
                probabilities=rounded([p0, p1]),
                visibility=v,
                means=rounded(clocks(p0, p1, work, c)),
                count_envelope=rounded([lo - 1e-10, hi + 1e-10]),
            )
        )
    v = [r["visibility"] for r in rows]
    sums = [sum(map(F, r["work"])) for r in rows]
    joint = common_loss(v, sums, c)
    assert abs(joint[0] - 1 / 3) < 1e-12 and abs(joint[1] - 1) < 1e-12
    for row in rows:
        row["visibility"] = round(row["visibility"], 12)
    return dict(
        release=source.RELEASE,
        run=source.RUN,
        manifest=source.PIN,
        seed=stock.SEED,
        shot=0,
        stock_sample_sha256=stock.SAMPLE,
        trigger=[str(x), str(y), str(z)],
        pairs_sha256=stock.PAIRS,
        partners=list(route["formed"]),
        faces=list(FACES),
        spare=dict(owner=C, row=ROW, stock=colour, sha256=DIGEST),
        trial_budget=trials,
        probability_margin=eps,
        columns=["arrival", "noise", "proposed_lapse"],
        replays=rows,
        common_step_and_contrast=rounded(joint),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    print(json.dumps(record(parser.parse_args().full), indent=2))
