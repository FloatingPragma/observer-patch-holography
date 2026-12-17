"""Compare a silent charge reading and a recorded electric sign on the same release."""

import json
import struct
from fractions import Fraction
from hashlib import sha256
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import expm_multiply, splu

from ....reciprocal_seam_v4.openwave.row_15 import nine_meter as source
from ... import dynamics as v5
from ...research.holography.receivers import assess, stream
from ..world.frames import admit

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "baryons" / "guide.json"
METER = Path(source.__file__).with_suffix(".json")
UNIT = 10**9


def register(ref):
    """Match actual v5 records to the historical address and exposure recipe."""
    data = json.loads(ARCHIVE.read_bytes())
    assert (
        data["manifest"]
        == stream.PIN
        == sha256((stream.ROOT / "manifest.json").read_bytes()).hexdigest()
    )
    assert data["join_pin"] == assess.HASH
    keys = [r["key"] for r in data["records"]]
    assert keys == ref["holders"]
    admit(keys)
    links = {}
    for i, row in enumerate(data["records"]):
        key, _, _, _, bits = struct.unpack("<IHHBH", bytes.fromhex(row["report"]))
        raw = bytes.fromhex(row["row24"])
        assert key == keys[i] and bits & 3 == raw[0]
        for nbr, d in zip(
            row["neighbors"], struct.unpack_from("<3H", raw, 8), strict=True
        ):
            if nbr in keys and d:
                links[i, keys.index(nbr)] = d
    assert all(links[j, i] == d for (i, j), d in links.items())
    assert {(i, j) for i, j in links if i < j} == {(k, k + 1) for k in range(9)} | {
        (1, 6)
    }
    depths = [links[k, k + 1] for k in range(9)]
    assert depths == ref["priorities"]
    order = sorted(range(9), key=depths.__getitem__)
    assert order[0] == 6
    ids = [sorted(keys).index(k) for k in keys]
    edges = [(ids[k], ids[k + 1]) for k in order]
    panel = v5.Sector(edges, dict.fromkeys(ids, 1), [0] * 9)
    full = [[order[k] for k in group] for group in panel.layers]
    assert full == ref["layers"]
    mobile = [j for j, k in enumerate(order) if k != 8]
    chain = v5.Sector([edges[j] for j in mobile], dict.fromkeys(ids[:9], 1), [0] * 8)
    assert [[order[mobile[k]] for k in row] for row in chain.layers] == ref["active"]
    assert (
        [[k for k in layer if k != 8] for layer in full]
        == ref["active"]
        == list(map(list, source.LAYERS))
    )
    return ids, edges, order


def primary(w, chart, left=0):
    ids, edges, order = chart
    labels = tuple(w[ids.index(i)] for i in range(10))
    field = left + np.cumsum([v5.Q[k] for k in w])
    assert field[-1] == 0
    links = tuple(map(int, field[order]))
    return (labels, links), v5.primary(labels, edges, links)


def vacancy(chart, companion):
    """Symmetric neutral locations vs. a fixed vacancy at 5. Keep every tape."""
    m = companion - 2
    slots = [5, 6, 8][:m]
    tapes = set()
    transfers = []
    for vacancy_at in slots:
        w = [1, 1, 2, 2, 3, 4, 4, 3, 4 if m == 3 else 5, 5]
        w[vacancy_at] = 0
        (_, start), outputs = primary(w, chart, v5.Q[companion])
        shift = mass = 0.0
        for (word, links, tape), amp in outputs.items():
            assert tape not in tapes
            tapes.add(tape)
            assert word.count(0) == 1
            assert links[0] - start[0] in (0, 1)
            shift += abs(amp) ** 2 * (links[0] - start[0])
            mass += abs(amp) ** 2
        assert abs(mass - 1) < 1e-12
        assert abs(shift - (vacancy_at == 6) / 2) < 1e-12
        transfers.append(Fraction(vacancy_at == 6, 2))
    assert transfers[0] == 0 and sum(transfers) == Fraction(1, 2)
    return {
        "slots": slots,
        "first_cut_up": [str(x) for x in transfers],
        "equal_mix_up": str(sum(transfers) / m),
        "symmetric_weight": str(Fraction(1, m)),
    }


def line(g, ref, name, companion):
    """Use the published phase as an inverse-iteration shift, never a profile target."""
    mask = np.repeat(g.data[0][:, 9] == companion, 5)
    a, b, c, d = [g.layer(group)[mask][:, mask] for group in source.LAYERS]
    sweep = d @ c @ b @ a
    shift = np.exp(-1j * ref[name]["phase"] / ref["unit"])
    size = sweep.shape[0]
    assert size == 1260
    lu = splu((sweep - shift * eye(size)).tocsc())
    x = np.ones(size, dtype=complex)
    for _ in range(3):
        x = lu.solve(x)
        x /= np.linalg.norm(x)
    z = np.vdot(x, sweep @ x)
    assert abs(z - shift) < 6e-10 and np.linalg.norm(sweep @ x - z * x) < 1e-11
    v = np.zeros(len(mask), complex)
    v[mask] = x
    return v, z


def record(v):
    return np.rint(UNIT * np.asarray(v)).astype(np.int64).tolist()


def forecast(keys, rates):
    """All rows per launch. Left cut f, charges a,b, then initial and ordinary final rate."""
    result = 0.0
    lookup = dict(zip(keys, rates, strict=True))
    for (f, a, b), (before, after) in lookup.items():
        if (f + a < 0) != (f + b < 0):
            d = ((f + a) ** 2 - (f + b) ** 2) / 216
            w = hypot(pi / 4, d)
            p = (pi / 4 * sin(w) / w) ** 2
            after = (1 - p) * before + p * lookup[f, b, a][0]
        result += a * after / 3
    return result


def trial(g, ref, name, companion, chart):
    w, _, _, cuts = g.data
    tape = None
    for layout in w[w[:, 9] == companion]:
        (labels, links), arms = primary(layout, chart)
        [((word, fields, seen), amp)] = arms.items()
        assert (word, fields, amp) == (labels, links, 1) and (
            tape is None or tape == seen
        )
        tape = seen
    q = np.array(v5.Q)[w]
    assert np.array_equal(np.cumsum(q, axis=1), cuts)
    x, z = line(g, ref, name, companion)
    charges = q / 3
    rows = []
    # At release write one optional sign bit. E3 and E4 remain fixed until C.
    paths = [x]
    for link in (3, 4):
        mark = np.repeat(cuts[:, link] < 0, 5)
        paths.extend((x * mark, x * ~mark))
    paths = np.column_stack(paths)
    bins = sorted(
        set(
            zip(
                cuts[w[:, 9] == companion, 3].tolist(),
                q[w[:, 9] == companion, 4].tolist(),
                q[w[:, 9] == companion, 5].tolist(),
                strict=True,
            )
        )
    )
    joint = np.array(
        [
            ((cuts[:, 3] == f) & (q[:, 4] == a) & (q[:, 5] == b)).astype(float)
            for f, a, b in bins
        ]
    )
    hist = []
    price = 0.0
    for t in range(5):
        probs = (abs(paths.reshape(-1, 5, 5)) ** 2).sum(1)
        rates = np.column_stack(
            [probs[:, 0], probs[:, 1:3].sum(1), probs[:, 3:].sum(1)]
        )
        assert np.max(abs(rates.sum(0) - 1)) < 1e-11
        if t <= 3:
            assert np.max(abs(rates[:, 0] - rates[:, 1])) < 1e-11
        if t < 3:
            assert np.max(abs(rates[:, 0] - rates[:, 2])) < 1e-11
        if t in (2, 3):
            hist.append(joint @ rates)
        profile = probs[:, 0] @ charges
        diff = np.diff(np.r_[0.0, probs[:, 0] @ cuts]) / 3
        assert np.max(abs(diff - profile)) < 1e-12
        assert (
            np.max(
                abs(
                    np.array(ref[name]["stops"][t % 4]["profile"]) / ref["unit"]
                    - profile
                )
            )
            < 1e-9
        )
        rows.append(record(rates.T @ charges[:, 4]))
        if t < 4:
            h = g.generator(source.LAYERS[t])
            price += np.vdot(paths[:, 0], h @ paths[:, 0]).real
            paths = expm_multiply(-1j * h, paths)
    assert np.linalg.norm(paths[:, 0] - z * x) < 1e-11
    assert np.max(abs(hist[0][:, 0] - hist[1][:, 0])) < 1e-11
    assert abs(price - ref[name]["duration"][0] / ref["unit"]) < 1e-9
    raw = np.column_stack([hist[0][:, 0], hist[1][:, 0]])
    marked = hist[1][:, 2]
    assert (
        abs(
            forecast(bins, raw[:, [0, 0]])
            - sum(a * p / 3 for (_, a, _), p in zip(bins, marked, strict=True))
        )
        < 1e-12
    )
    shell = [
        sum(y for j, y in enumerate(profile[:9]) if abs(j - 4) == r) for r in range(5)
    ]
    return {
        "vacancy": vacancy(chart, companion),
        "duration_and_phase": record([price, -np.angle(z)]),
        "profile": record(profile),
        "shell": record(shell),
        "centre_t0_to_4": rows,
        "bins": [
            [*key, *rates]
            for key, rates in zip(
                bins, record(np.column_stack([raw, marked])), strict=True
            )
        ],
    }


def report():
    raw = METER.read_bytes()
    ref = json.loads(raw)
    chart = register(ref)
    g = source.guide(False)
    return {
        "manifest": stream.PIN,
        "guide_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "source_sha256": sha256(raw).hexdigest(),
        "unit": UNIT,
        "centre_columns": ["ordinary", "left_negative_bit", "right_negative_bit"],
        "bin_columns": [
            "E3",
            "q4",
            "q5",
            "before",
            "ordinary_after",
            "right_bit_after",
        ],
        "N": trial(g, ref, "N", 4, chart),
        "P": trial(g, ref, "P", 5, chart),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
