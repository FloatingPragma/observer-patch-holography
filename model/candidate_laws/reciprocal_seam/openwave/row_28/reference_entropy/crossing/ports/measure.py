"""Exact action algebra at one receiver. Joint return controls use the chart cohort."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt

import numpy as np

from .acquire import HERE, WORDS, opening

j = opening.j
AXES = (0, 1, 4)
BLADES = (0, 1, 4, 6, 12)
CONTRASTS = ((0, 1, 1, 0, -1), (1, -1, -1, 1, 0), (-1, 0, 0, -1, 1))
PANEL = HERE / "panel.json"
DIGEST = "3ef6602afbab5c3b1e45c3091c0243f99e742b38abff8afb375c4aacc723ffca"


def nullity(operators):
    """Dimension over the cyclotomic field of all simultaneous commutants."""
    n = operators[0].shape[0]
    rows = []
    for operator in operators:
        u = operator.to_list()
        for a in range(n):
            for b in range(n):
                rows.append(
                    [
                        (u[a][p] if r == b else j.FIELD.zero)
                        - (u[r][b] if p == a else j.FIELD.zero)
                        for p in range(n)
                        for r in range(n)
                    ]
                )
    return n * n - j.matrix(rows).rank()


def colour(u):
    return u.extract(range(3), range(3))


def certificate():
    directory = opening.RS / "coupled"
    trials = json.loads((directory / "table-contract.json").read_bytes())["trials"]
    entries = json.loads((directory / "gauge/atomic-rechart.json").read_bytes())[
        "port_maps_and_native_word_witnesses"
    ]
    generators, opposite = j.turns()
    chart, back, perm = j.chart_pair(30, entries, generators, opposite)
    pulses = {}
    for p in range(12):
        for sign in (-1, 1):
            u = back * j.pulse(generators[p], 5 * sign) * chart
            assert u == j.pulse(generators[perm[p]], 5 * sign)
            pulses[p, sign] = u
    words = [j.chain([pulses[p, s] for p, s in t]) for t in trials]
    assert len(words) == 157
    safe = [i for i, u in enumerate(words) if j.zero_flux(u) == u]
    assert len(safe) == 13 and safe[0] == 0
    for i in safe[1:]:
        (p, s), (q, t) = trials[i]
        assert s == t == 1 and q == opposite[p]
    pair = []
    for p, (i, k) in zip(AXES, WORDS, strict=True):
        assert i in safe and k in safe
        assert trials[i] == [[p, 1], [opposite[p], 1]] == trials[k][::-1]
        assert words[i] == words[k]
        pair.append(words[i])
    # On the entire stock the weak actions coincide, even for different axes.
    phase = j.Z**5
    assert all(
        u.extract([3, 4], [3, 4]) == j.matrix([[phase**-1, 0], [0, phase**-1]])
        for u in pair
    )
    axes = list(map(colour, pair))
    eye = j.DomainMatrix.eye(3, j.FIELD).to_dense()
    projectors = [
        (eye.scalarmul(phase) - u).scalarmul(j.FIELD.one / (phase - 1)) for u in axes
    ]
    assert all(p * p == p and p.rank() == 1 for p in projectors)
    span = j.matrix(
        [sum((p * q).to_list(), []) for p in projectors for q in projectors]
    ).rank()
    assert span == 9
    charges = j.matrix(
        [[q if i == k else 0 for k in range(5)] for i, q in enumerate(j.CHARGES)]
    )
    dims = [nullity(axes[:i]) for i in (1, 2, 3)]
    singles = [colour(pulses[p, 1]) for p in range(3)]
    assert dims == [5, 2, 1] == [nullity(singles[:i]) for i in (1, 2, 3)]
    assert nullity(pair) == 5 and nullity(pair + [charges]) == 3
    # Predictions for the calibrated opening. The signed permutation and
    # return are both implemented in the active receiver's local frame.
    menu = list(j.probe_blades())
    blades = [j.constant_matrix(menu[b][1]) for b in BLADES]
    expected = []
    for p, u in zip(AXES, pair, strict=True):
        inv = pulses[p, -1] * pulses[opposite[p], -1]
        assert inv * u == j.DomainMatrix.eye(5, j.FIELD).to_dense()
        expected.append(j.held_plus(u, inv, blades))
    return dict(
        charge_preserving_trials=safe,
        corrected_port_pairs=[
            list(map(perm.__getitem__, (p, opposite[p]))) for p in AXES
        ],
        colour_commutant=dims,
        product_span=span,
        stock_commutant=5,
        with_charge_meter=3,
    ), expected


def contrasts(counts, expected):
    assert counts.shape == (2, 3, 24, 2)
    assert np.all(counts[..., 0] > 0)
    assert np.all((counts[..., 1] >= 0) & (counts[..., 1] <= counts[..., 0]))
    total = int(counts[..., 0].sum())
    out = []
    for i, vector in enumerate(CONTRASTS):
        k = (i + 1) % 3
        delta = v = Q(0)
        pred = j.FIELD.zero
        for pos, (b, w) in enumerate(zip(BLADES, vector, strict=True)):
            pred += w * (expected[i][pos] - expected[k][pos])
            for c in counts:
                coeff = Q(w * int(c[..., 0].sum()), total)
                for idx, sgn in ((i, 1), (k, -1)):
                    n, hits = map(int, c[idx, b])
                    delta += sgn * coeff * Q(hits, n)
                    v += coeff * coeff / n
        # ln(600)<6.4 gives both tails of all three comparisons at 99%.
        unit = 10**6
        r = Q(16, 5) * v * unit**2
        error = 1 + isqrt(r.numerator // r.denominator)
        prediction = opening.enclose(opening.real(pred))
        assert delta > Q(error, unit)
        assert all(abs(delta - Q(a, 10**9)) < Q(error, unit) for a in prediction)
        out.append(
            dict(
                axes=[AXES[i], AXES[k]],
                weights=list(vector),
                contrast=str(delta),
                squared_ranges=str(v),
                radius_millionths=error,
                expected_billionths=prediction,
            )
        )
    return out


def record():
    opening.iv.dps = 42
    raw = PANEL.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    panel = json.loads(raw)
    assert panel["manifest_sha256"] == opening.MANIFEST
    assert (
        panel["files"] == json.loads((HERE.parent / "panel.json").read_bytes())["files"]
    )
    assert panel["words"] == [list(t) for t in WORDS]
    assert (
        panel["example"]["terminal"][0] == 30
        and panel["example"]["terminal"][1] in WORDS[0]
    )
    source, receiver = panel["example"]["left"], panel["example"]["right"]
    assert source[6] == 1 == receiver[6] + receiver[3] - receiver[4]
    assert source[3] == -receiver[3] and source[4] == receiver[4] == 0
    data, expected = certificate()
    counts = np.array(panel["counts"])
    return dict(
        release=panel["release"],
        manifest_sha256=opening.MANIFEST,
        panel_sha256=DIGEST,
        example=panel["example"],
        **data,
        observations=int(counts[..., 0].sum()),
        by_load_and_axis=counts[..., 0].sum(axis=2).tolist(),
        blades=list(BLADES),
        comparisons=contrasts(counts, expected),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(record(), indent=2))
