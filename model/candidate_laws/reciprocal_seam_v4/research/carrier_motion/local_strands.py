"""A seven-rate local comparison for the 120-word strict release."""

import json
from itertools import combinations, product

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx

from . import strand_clock as clock
from . import strand_motion as law
from .registration import HERE, digest

CLOCK = HERE / "strand_clock.json"
MOTION = HERE / "strand_motion.json"
LAGS = (7, 9, 10, 11, 12, 13, 14)
UNSIGNED = (11, 5, 8, 4, 10, 14, 12, 2)
TOL = 5e-11


def upper(x):
    return float(np.nextafter(float(x.upper()), np.inf))


def lower(x):
    return float(np.nextafter(float(x.lower()), -np.inf))


def check_symmetry(s, w, event):
    words = [tuple(word) for word in w]
    flip = np.array(
        [words.index(tuple({2: 3, 3: 2}.get(x, x) for x in row)) for row in w]
    )
    assert np.array_equal(flip[flip], np.arange(120))
    assert np.array_equal(np.asarray(s.fluxes)[flip], s.fluxes)
    for t in s.swaps:
        assert np.array_equal(t[flip], flip[t])
    assert np.array_equal(event[flip], event) and np.array_equal(w[flip] == 1, w == 1)
    ii = np.flatnonzero(event == law.ZERO)
    assert w[ii].tolist() == [
        [2, 4, 5, 3, 1],
        [2, 5, 4, 3, 1],
        [3, 4, 5, 2, 1],
        [3, 5, 4, 2, 1],
    ]
    assert np.array_equal(flip[ii], ii[[2, 3, 0, 1]])
    return ii


def feature(X):
    # The launch involution exchanges (0,1) with (2,3).
    f = [
        X[0, 0].real,
        X[1, 1].real,
        X[0, 1].real,
        X[0, 1].imag,
        X[0, 2].real,
        X[1, 3].real,
        X[0, 3].real,
        X[0, 3].imag,
    ]
    assert all(
        (X[i, j] - X[i ^ 2, j ^ 2]).contains(0) for i in range(4) for j in range(4)
    )
    return f


def expanded(X):
    return [X[i, i].real for i in range(4)] + [
        q for i, j in combinations(range(4), 2) for q in (X[i, j].real, X[i, j].imag)
    ]


def extension(single, other):
    # Independently certify each exact spanning claim. For the noise
    # bound centre any effect at I/2, then use entrywise bounds.
    def certify(rows):
        M = arb_mat(rows)
        det = abs(M.det())
        assert det > 0
        inverse = M.inv().tolist()
        bound = upper(sum(sum(abs(q) for q in row[1:]) for row in inverse) / 2)
        return {"determinant_lower": lower(det), "all_effect_gain": bound}

    return {
        "only_2_at_1_to_15": certify(single[:1] + other),
        "add_2_at_7_to_14": certify(single + other[6:14]),
    }


def probability(v, phase=-1):
    # Odd or even order on BC, with 2 at A, 3 at D.
    return (v[0] + v[1]) / 2 + phase * v[2]


def tables(s, w, event):
    idx = check_symmetry(s, w, event)
    U = clock.enclose(s)
    V = acb_mat(np.eye(120, dtype=int)[:, idx].tolist())
    units = feature(acb_mat(np.eye(4, dtype=int).tolist()))
    probes = {"A": [units], "E": [units]}
    eye = expanded(acb_mat(np.eye(4, dtype=int).tolist()))
    singles = {h: [eye] for h in probes}
    other = {h: [] for h in probes}
    full = []
    bins = []
    hits = []
    for t in range(1, 16):
        V = U * V
        rows = V.tolist()

        def comparison(keep, rows=rows):
            Q = acb_mat([rows[j] for j in np.flatnonzero(keep)])
            return Q.conjugate().transpose() * Q

        def effect(keep, comparison=comparison):
            return feature(comparison(keep))

        for home, k in [("A", 0), ("E", 4)]:
            other[home].append(expanded(comparison(w[:, k] == 2)))

        if t in LAGS:
            for home, k in [("A", 0), ("E", 4)]:
                q = comparison(w[:, k] == 1)
                probes[home].append(feature(q))
                singles[home].append(expanded(q))
        if t in law.RETURNS:
            full.extend(effect(event == k) for k in range(30))
            labels = np.minimum(event, law.REVERSE[event])
            unsigned = [effect(labels == k) for k in law.HALF]
            if t == 6:
                bins = unsigned
            hits.append(effect(np.isin(labels, law.GROUPS[law.RETURNS.index(t)])))
    extra = {h: extension(singles[h], other[h]) for h in probes}
    return probes, full, hits, bins, extra


def clicks(held, home):
    # Mask all other delays before taking the one-bit marginal.
    take = [i for i, label in enumerate(held["labels"]) if home not in label]
    assert len(take) == 6
    return [sum(arb(str(held["pair_probabilities"][t][i])) for i in take) for t in LAGS]


def panel(home, probes, full, hits, held, record):
    H = arb_mat(probes)
    det = abs(H.det())
    if not det > 0:
        raise ValueError("Incomplete local comparisons")
    inverse = H.inv()
    y = clicks(held, home)
    reference = [probability(q) for q in probes[1:]]
    discrepancy = max(upper(abs(a - b)) for a, b in zip(y, reference, strict=True))
    assert discrepancy < TOL
    dephased = [(q[0] + q[1]) / 2 for q in probes[1:]]
    dephase = max(lower(abs(a - b)) for a, b in zip(y, dephased, strict=True))
    total = [sum(row) for row in zip(*hits, strict=True)]
    scores = arb_mat(full + hits + [total]) * inverse
    S = scores.tolist()
    prediction = [
        row[0] for row in (scores * arb_mat([[arb(1)], *[[x] for x in y]])).tolist()
    ]
    gains = [upper(sum(abs(x) for x in row[1:])) for row in S]
    assert min(abs(x) for x in S[-1][1:]) > 0
    assert max(x.rad() for row in S for x in row) < arb("1e-20")
    # All effects lie inside the box with centre I/2 and coordinate
    # half-width 1/2. The identity has no click coefficients.
    corners = arb_mat([list(v) for v in product((-1, 1), repeat=8)]) * inverse
    universal = max(upper(sum(abs(x) for x in row[1:]) / 2) for row in corners.tolist())
    gap = 0.0
    for j, t in enumerate(law.RETURNS):
        for k, val in enumerate(held["pair_probabilities"][t]):
            i = j * 30 + k
            assert abs(probability(full[i]) - arb(str(val))) < arb("1e-11")
            err = upper(abs(prediction[i] - arb(str(val))))
            assert err < gains[i] * TOL + 1e-11
            gap = max(gap, err)
    rates = record["terminal_receivers"][home]["hits"]
    binerr = []
    for j, n in enumerate(rates):
        diff = upper(abs(prediction[150 + j] - arb(n) / record["shots"]))
        assert diff < record["simultaneous_error"] + gains[150 + j] * TOL
        binerr.append(diff)
    estimate = prediction[-1]
    sufficient = lower((estimate - 2 - arb(TOL) * gains[-1]) / 3)
    coarse = [round(float(a) * 16) for a in y]
    assert all(
        abs(a - arb(y0) / 16) < arb(1) / 32 for a, y0 in zip(y, coarse, strict=True)
    )
    coarse_score = S[-1][0] + sum(
        x * i / 16 for x, i in zip(S[-1][1:], coarse, strict=True)
    )
    bound = lower((coarse_score - 2 - gains[-1] * (arb(1) / 32 + arb(TOL))) / 3)
    # A single terminal yes/no probability for the total. The signs say
    # which delays use a complement. Freeze integer lottery tickets.
    scale = 10**10
    b, *tickets = [round(float(v) * scale) for v in S[-1]]
    loss = sum(
        abs(v - arb(n) / scale) for v, n in zip(S[-1], [b, *tickets], strict=True)
    )
    assert loss < arb("1e-9")
    mass = sum(map(abs, tickets))
    offset = b + sum(min(t, 0) for t in tickets)
    threshold = (arb(2) * scale - offset + scale * loss) / mass
    yes = (
        sum(abs(t) * (r if t > 0 else 1 - r) for t, r in zip(tickets, y, strict=True))
        / mass
    )
    assert yes - TOL > threshold
    return {
        "one_bit": {
            "tickets": tickets,
            "scale": scale,
            "intercept": b,
            "mass": mass,
            "coefficient_error": upper(loss),
            "plane_threshold": upper(threshold),
            "yes_lower": lower(yes - arb(TOL)),
            "margin": lower(yes - arb(TOL) - threshold),
        },
        "nearest_sixteenth": coarse,
        "coarse_fraction_lower": bound,
        "home": home,
        "local_marginals": [float(x) for x in y],
        "determinant_lower": lower(det),
        "calibration_error": discrepancy,
        "dephased_launch_disagreement": dephase,
        "weights_hits_and_total": [[float(v) for v in r] for r in S[150:]],
        "every_symmetric_effect_gain": universal,
        "maximum_placement_gain": max(gains[:150]),
        "five_gains": gains[150:155],
        "sum_gain": gains[-1],
        "reserve_150_max": gap,
        "measured_hit_counts": rates,
        "count_discrepancies": binerr,
        "predicted_five": [float(v) for v in prediction[150:155]],
        "predicted_total": float(estimate),
        "fraction_lower": sufficient,
        "predicted_table": np.asarray([float(v) for v in prediction[:150]])
        .reshape(5, 30)
        .tolist(),
    }


def make():
    source, _ = law.born.archive()
    held = json.loads(CLOCK.read_bytes())
    record = json.loads(MOTION.read_bytes())
    for r in (held, record):
        assert all(
            r["source"][k] == source[k]
            for k in ("manifest_sha256", "run", "release", "guide")
        )
    assert record["calibration"][CLOCK.name] == digest(CLOCK)
    assert record["calibration"]["free_pair.json"] == digest(HERE / "free_pair.json")
    assert record["terminal_returns"] == list(law.RETURNS)
    assert record["ordered_events"] == [law.name(i) for i in range(30)]
    assert held["held"]["labels"] == [
        q.replace("/", "") for q in record["ordered_events"]
    ]
    assert record["unsigned_groups"] == [
        [law.name(i) for i in group] for group in law.GROUPS
    ]
    s, w, event, _ = law.apparatus()
    with ctx.workprec(192):
        probes, full, hits, bins, extra = tables(s, w, event)
        D = abs(arb_mat([bins[j] for j in UNSIGNED]).det())
        assert D > 0
        rows = [
            panel(home, probes[home], full, hits, held["held"], record)
            for home in ("A", "E")
        ]
    return {
        "source": record["source"],
        "inputs": {
            file.name: digest(file)
            for file in (CLOCK, MOTION, HERE / "free_pair.json", HERE / "opening.json")
        },
        "scope": "One colour-1 terminal probability per delay. Calculated marginals on the strict launch. No fresh colour sampling. Reserved hit counts use the supplied strand_motion comparator.",
        "scan": LAGS,
        "targets": law.RETURNS,
        "order": record["ordered_events"],
        "tolerance": TOL,
        "cycle_six_unsigned_basis": [law.name(law.HALF[i]) for i in UNSIGNED],
        "target_determinant_lower": lower(D),
        "alternative_readers": extra,
        "reserved_shots": record["shots"],
        "reserved_error": record["simultaneous_error"],
        "homes": rows,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
