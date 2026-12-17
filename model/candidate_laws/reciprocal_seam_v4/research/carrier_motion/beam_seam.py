"""Signed transfer through a moving central release on the two calibrated stars.

The forecast uses only the earlier ruler and return receipts. The local
geometry enters separately to prove that the pulses miss the active bonds.
"""

import json
from cmath import phase
from itertools import combinations_with_replacement, pairwise, product
from math import exp

import numpy as np
from scipy.sparse import csr_matrix

from . import seam_return as old
from .registration import HERE, digest

SOURCE = HERE / "beam_seam_signs.json"
CHART = HERE / "outer_chart.json"
PIN = "cd9cccdb0247f5427a230aa2694c36ac05f535c1952b4bc46f09fea88a3f8320"
U = old.UNIT
EPS = old.base.jp.EPS
HOME = 1549354128
OTHER = 1549486176
Q = np.array(
    [
        [1, 0, 1, 0, 1, 0, 1, 0, 0, -1],
        [0, -1, 1, 0, 0, 0, 2, 0, 0, 1],
        [0, 0, 0, -1, 0, -1, 1, 1, -1, 1],
    ]
)
EXTERIOR = [603, 882, 1026]
INVERSE = np.array([[1, -1, 2], [0, 1, -2], [0, 0, 1]])
OFFSET = np.array([2, 3, 1.5])
RADII = 729 * U * abs(INVERSE).sum(axis=1)


def geometry(tours):
    support = json.loads(CHART.read_bytes())["support"]
    e = np.array(support["field"])
    a = np.array(support["areas"])
    C = csr_matrix(
        (
            np.tile([1, -1], len(e)),
            (np.repeat(np.arange(len(e)), 2), e[:, -2:].ravel() % (len(a) + 1)),
        ),
        shape=(len(e), len(a) + 1),
    )[:, :-1]
    ix = {}
    for k, (x, _, y, *_) in enumerate(e):
        ix[str(x), str(y)] = k, -1
        ix[str(y), str(x)] = k, 1
    V = np.zeros((len(e), 10), int)
    for j, cycle in enumerate(tours):
        for pair in pairwise(cycle + cycle[:1]):
            k, sgn = ix[pair]
            V[k, j] = sgn
    ids = np.flatnonzero((e[:, 0] == HOME) | (e[:, 2] == HOME))
    assert len(ids) == 3 and e[ids[-1], 2] == OTHER and np.all(e[ids, 0] == HOME)
    z = np.zeros((len(e), 3), int)
    z[ids] = np.eye(3, dtype=int)
    return V, C, z, a, e[:, -1] < 0


def moments(V, C, z, a, boundary):
    """R integer projections of (12 C A^-1 C^t)^n to the three active bonds."""
    r = []
    for j in range(4):
        assert not np.any(z[boundary])
        r.append(z.T @ V)
        if j == 3:
            break
        h = C.T @ z
        moving = np.flatnonzero((a != 1) & np.any(h, axis=1))
        if j < 2:
            assert not np.any(h[EXTERIOR])
            assert not np.any(h[a != 1, 2])
            assert not np.any((C.T @ V @ Q.T)[moving])
            assert set(moving).issubset({473})
        else:
            matrix = -(C.T @ V @ Q.T) * h[:, 2:3]
            marked = np.flatnonzero((a != 1) & np.any(matrix, axis=1))
            assert marked.tolist() == [474, 603, 882, 1026]
            assert matrix[474].tolist() == [0, 0, 144]
            coeff = -(C.T @ V @ Q.T)[EXTERIOR] * h[EXTERIOR, 2:3]
            assert np.array_equal(INVERSE @ coeff.T, 144 * np.eye(3))
        if np.any((12 * h) % a[:, None]):
            raise ValueError("changed support or denominator")
        z = C @ ((12 * h) // a[:, None])
    return np.stack(r)


def shortest(r):
    """Exhaust all signed words, reducing cancellations to a net lap vector."""
    columns = r[:3].reshape(-1, 10)
    candidates = set()
    for length in range(1, 6):
        for word in combinations_with_replacement(range(20), length):
            weights = np.bincount(word, minlength=20)
            if np.any(weights[:10] * weights[10:]):
                continue
            v = weights[:10] - weights[10:]
            if not np.any(columns @ v):
                candidates.add(tuple(v))
        if candidates:
            break
    expected = {tuple(s * q) for q in Q[:2] for s in (-1, 1)}
    if candidates != expected:
        raise ValueError("wrong null circuits")
    return length, len(candidates) // 2


def forecast():
    data = json.loads(old.base.INPUT.read_bytes())
    reference = json.loads(old.INPUT.read_bytes())
    rows = []
    for earlier, panel in zip(data["receivers"], reference["panels"], strict=True):
        before, _ = old.earlier(earlier)
        V, one = old.decode(data["tours"], panel, earlier["calibration"])
        solution = old.forecast(data["tours"], before, V, one, reference["laps"])
        rows.append(Q @ solution["prediction"])
    return np.stack(rows)


def ordered(series, cal):
    a, b = cal["passive"]
    steps = {}
    for row in series:
        interval = old.base.ct.difference(row["clock"], a) / old.base.ct.difference(
            b, a
        )
        times = [i for i in range(4) if interval.lo <= i <= interval.hi]
        if len(times) != 1 or times[0] in steps:
            raise ValueError("clock")
        steps[times[0]] = row
    return [steps[i] for i in range(4)]


def pairs(total):
    """Enumerate two unknown positive integer denominators without a cutoff."""
    delta = 729 * U
    lo = total - delta
    if lo <= 0:
        raise ValueError("unresolved sum")
    out = set()
    # Smaller denominator m obeys 2/m >= lo.
    for m in range(1, int(2 / lo) + 2):
        if 1 / m > total + delta:
            continue
        if lo <= 1 / m:
            raise ValueError("unbounded second denominator")
        for n in range(m, int(1 / (lo - 1 / m)) + 2):
            if abs(1 / m + 1 / n - total) <= delta:
                out.update([(m, n), (n, m)])
    return sorted(out)


def four_counts(observed):
    a, b, c = 729 * observed + np.array([2, 3, 2])
    return [
        [i, j, k, m]
        for i, j in pairs(a)
        for k, m in pairs(c)
        if abs(1 / j + 2 / k - b) <= 729 * U
    ]


def invert(observed):
    reciprocals = INVERSE @ (729 * observed + OFFSET)
    options = []
    for x, r in zip(reciprocals, RADII, strict=True):
        if x - r <= 0:
            raise ValueError("unbounded multiplicity")
        options.append(
            [j for j in range(1, int(1 / (x - r)) + 2) if abs(x - 1 / j) <= r]
        )
    return {
        "admitted_603_882_1026_474": four_counts(observed),
        "reciprocal_estimates": reciprocals.tolist(),
        "marginal_integer_counts": options,
        "admitted_triples": [
            list(triple)
            for triple in product(*options)
            if np.max(
                abs(
                    np.array([[1, 1, 0], [0, 1, 2], [0, 0, 1]]) @ (1 / np.array(triple))
                    - OFFSET
                    - 729 * observed
                )
            )
            <= 729 * U
        ],
    }


def decode(panel, n, pred):
    cal = panel["calibration"]
    unit = old.base.jp.units(cal)["idle"]
    gain = abs(old.signed(panel["unit"]))
    if gain < 0.105:
        raise ValueError("gain")
    table = {}
    for name, series in panel["samples"].items():
        rows = ordered(series, cal)
        source = np.array([r["leaf"] for r in rows]) / n
        spreads = float(np.max(np.ptp(source, axis=1)))
        if spreads > 2 * EPS:
            raise ValueError("pilot changed the charge record")
        z = np.array([[old.base.field(v) for v in r["signs"]] for r in rows])
        off = z[:, 0]
        reversal = max(
            abs(np.angle(z[:, 1::2] * z[:, 2::2] / off[:, None] ** 2)).ravel()
        )
        signed = np.angle(z[:, 1::2] / z[:, 2::2]) / (2 * gain)
        if (
            reversal > 7e-6
            or abs(signed[:3]).max() > U
            or np.ptp(abs(z), axis=1).max() > 2e-6
        ):
            raise ValueError("changed prehistory, visibility or reversal")
        obs = signed[-1]
        delta = obs - pred
        table[name] = {
            "max_prior": float(abs(signed[:3]).max()),
            "source_spread": spreads,
            "leaf_off": source[-1, 0],
            "off_phase": phase(off[-1]),
            "off_visibility": abs(off[-1]),
            "third": obs.tolist(),
            "residual": delta.tolist(),
            **invert(obs if panel["home"] == HOME else -obs),
        }
    if max(
        max(abs(np.array(table[m]["residual"]))) for m in ("active", "parked")
    ) > U * (1 + 36 / 81):
        raise ValueError("missed terminal response")
    return {
        "home": panel["home"],
        "gain": gain,
        "idle_unit": unit,
        "prediction": pred.tolist(),
        "comparison": table,
    }


def make():
    predictions = forecast()
    d = json.loads(SOURCE.read_bytes())
    assert digest(SOURCE) == PIN and digest(CHART) == d["registration_sha256"]
    assert d["trials"] == old.base.cm.N and np.array_equal(d["laps"], Q)
    data = json.loads(old.base.INPUT.read_bytes())
    assert data["manifest_sha256"] == d["manifest_sha256"]
    base = geometry(data["tours"])
    r = moments(*base)
    length, count = shortest(r)
    signs = -r[-1, -1] @ Q.T
    assert np.all(r[:3] @ Q.T == 0)
    assert np.array_equal(signs * 8748, -np.array([16, 26, 15]) * 108**3)
    assert np.array_equal(INVERSE @ (signs + 1728 * OFFSET), 1728 // base[3][EXTERIOR])
    panels = [
        decode(panel, d["trials"], predictions[i])
        for i, panel in enumerate(d["panels"])
    ]
    for response in panels:
        trials = response["comparison"]
        centre = trials["active"]
        h = 1 if response["home"] == HOME else -1
        if any(
            trials[key]["admitted_triples"] != [goal]
            for key, goal in [
                ("active", [3, 3, 4]),
                ("parked", [3, 3, 4]),
                ("twin", [2, 6, 3]),
                ("changed_one", [1, 3, 4]),
                ("changed_other", [3, 1, 4]),
            ]
        ):
            raise ValueError("admissible coefficients")
        if any(
            trials[key]["admitted_603_882_1026_474"] != [[3, 3, 4, 2]]
            for key in ("active", "parked")
        ):
            raise ValueError("expanded inverse")
        if not (0.49 < centre["leaf_off"] < 0.51 and trials["parked"]["leaf_off"] == 0):
            raise ValueError("charge control")
        for key, expected in (
            ("active", [-16, -26, -15]),
            ("parked", [-16, -26, -15]),
            ("changed_one", [-8, -26, -15]),
            ("changed_other", [-8, -18, -15]),
            ("twin", [-16, -26, -14]),
        ):
            if (
                np.max(
                    abs(h * np.array(trials[key]["third"]) - np.array(expected) / 8748)
                )
                > U
            ):
                raise ValueError("control")
    return {
        "input_digests": {
            p.name: digest(p) for p in (SOURCE, old.base.INPUT, old.INPUT, CHART)
        },
        "manifest_sha256": d["manifest_sha256"],
        "scope": "Calibrated signed field comparison. The joint split and the correspondence of the passive intervals are inputs.",
        "shortest_laps": length,
        "shortest_up_to_sign": count,
        "tours": Q.tolist(),
        "exact_numerators": signs.tolist(),
        "denominator": 108**3,
        "earlier_error_cost": 36 * U / 81,
        "reciprocal_error": RADII.tolist(),
        "individual_allowance": U,
        "union_for_24000": 2 * 24000 * exp(-2 * d["trials"] * (EPS - 1e-12) ** 2),
        "panels": panels,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))
