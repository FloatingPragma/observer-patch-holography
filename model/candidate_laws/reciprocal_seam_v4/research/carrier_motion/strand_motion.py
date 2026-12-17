"""Joint records of a strict birth and two named colours at fixed electric loading."""

import json
from itertools import combinations, pairwise, product
from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE
from . import birth_track as bt
from . import born
from . import drift_blind as m
from .registration import HERE, digest

NAMES = ["".join("ABCDE"[i] for i in q) for q in born.SITES]
JOINT = [
    (i, j)
    for i, x in enumerate(born.SITES)
    for j, y in enumerate(born.SITES)
    if not set(x) & set(y)
]
ZERO = JOINT.index((4, 2))


def apparatus():
    src, trials = born.archive()
    keys = src["guide"]
    ix = np.argsort([row[-1] for row in src["contacts"]])
    sector = born.Sector(
        [(keys[i], keys[i + 1]) for i in ix],
        dict(zip(keys, [2, 4, 5, 3, 1], strict=True)),
        np.array([1, 1, -2, -1])[ix],
    )
    assert sector.exterior == (0,) * 5 and len(sector.words) == 120
    assert [sorted(map(int, ix[list(layer)])) for layer in sector.layers] == trials[
        "schedule"
    ]
    words = np.array(sector.words)[:, [sector.owners.index(v) for v in keys]]
    pairs = np.array(
        [
            [
                born.SITES.index(tuple(i for i, s in enumerate(word) if s in duo))
                for duo in [(4, 5), (2, 3)]
            ]
            for word in words
        ]
    )
    event = np.array([JOINT.index(tuple(row)) for row in pairs])
    assert np.all(np.bincount(event) == 4)
    field = np.array(sector.fluxes)[:, np.argsort(ix)]
    np.testing.assert_array_equal(cut_reader(field, words == 1), event)
    launches = []
    for side in [0, 1]:
        launch = np.zeros(len(words))
        for term in born.repair_terms(6, 0, -2):
            if term.collar[0] == side:
                row = np.flatnonzero(
                    np.all(words == [2, term.left, term.right, 3, 1], axis=1)
                ).item()
                assert field[row].tolist() == [1, term.flux, -2, -1]
                launch[row] += float(term.amplitude) * np.sqrt(2.0)
        assert np.isclose(launch @ launch, 1) and np.all(event[launch != 0] == ZERO)
        launches.append(launch)
    np.testing.assert_array_equal(*launches)
    return sector, words, event, launch


def sites():
    c = bt.pilot_frame()[np.array(JOINT)]
    return np.stack([c[:, 0], c[:, 1], c[:, 0] - c[:, 1]])


def stops(n=42):
    sector, _words, event, X = apparatus()
    gates = [expm(-1j * sector._generator(layer)) for layer in sector.layers]
    data = []
    for k in range(n + 1):
        data.append(np.bincount(event, abs(X) ** 2))
        X = gates[k % 3] @ X
    return np.array(data)


def monitored(U, labels, launch, repeats):
    # Record just the pair placements. Coherences between the four
    # orders inside a placement survive. Return only nonzero records.
    bins = np.stack([np.flatnonzero(labels == k) for k in range(30)])
    history = np.array([[ZERO]])
    states = launch[bins[[ZERO]]]
    for n in repeats:
        action = np.linalg.matrix_power(U, n)
        B = action[bins[:, :, None, None], bins.T[None, None, :, :]].transpose(
            3, 0, 1, 2
        )
        v = np.einsum("nijk,nk->nij", B[history[:, -1]], states)
        hits = np.where(np.linalg.norm(v, axis=-1) > 1e-15)
        states = v[hits]
        history = np.column_stack([history[hits[0]], hits[1]])
    probabilities = (abs(states) ** 2).sum(-1)
    assert abs(probabilities.sum() - 1) < 1e-12
    return history, probabilities


def unitary(sector):
    u = np.eye(len(sector.words))
    for layer in sector.layers:
        u = expm(-1j * sector._generator(layer)) @ u
    return u


# The following bins are fixed before drawing any counts.  They partition
# the 14 noninitial *unordered* placements.  Their signs are immaterial.
RETURNS = (1, 2, 3, 5, 6)
GROUPS = ((3, 4), (1, 9), (0, 2, 7, 10), (17, 20), (5, 8, 11, 14))
REVERSE = np.array([JOINT.index((j, i)) for i, j in JOINT])
HALF = np.flatnonzero(REVERSE > np.arange(30))
SWAP = int(REVERSE[ZERO])
WITNESS = np.array([ZERO, SWAP, JOINT.index((5, 1)), JOINT.index((7, 0))])
SHOTS = 2**24
EPS = 1e-5
TIME = 5.0
RADIUS = 2.1e-5


def cut_reader(field, one):
    # Measure the indicated function irreversibly only AFTER thresholding.
    # An exact cut transcript would also measure the order inside W.
    a = np.arange(1, 5) - field
    n = (a % 4) + (a // 4)
    W = np.diff(np.column_stack([np.zeros(len(n)), n, 2 * np.ones(len(n))]), axis=1)
    if not (
        np.isin(W, [0, 1]).all()
        and np.all(one.sum(axis=1) == 1)
        and not np.any(W * one)
    ):
        raise ValueError("Incompatible cuts and spectator")
    V = 1 - W - one
    return np.array(
        [
            JOINT.index(tuple(born.SITES.index(tuple(np.flatnonzero(r))) for r in rows))
            for rows in zip(W, V, strict=True)
        ]
    )


def name(j):
    return "/".join(NAMES[k] for k in JOINT[j])


def pulse(d):
    # Equal launches with positive and negative polarities. A signed
    # sample needs one orientation bit more than the difference magnitude.
    f = 1 / np.sqrt(TIME**2 - d[np.array(born.SITES)]).prod(axis=1)
    i, j = np.array(JOINT).T
    return f[i] - f[j]


def locate(tape, table, absolute=False):
    levels, ids = (abs(table[HALF]), HALF) if absolute else (table, np.arange(30))
    if np.diff(np.sort(levels)).min() <= 2 * (EPS + 1e-8):
        raise ValueError("Overlapping receiver levels")
    dist = abs(tape[..., None] - levels)
    if np.max(dist.min(axis=-1)) > EPS + 1e-8:
        raise ValueError("Off-scale pulse")
    return ids[dist.argmin(axis=-1)]


def panels():
    with np.load(m.t.FILE) as tape:
        a, e = m.panels(tape)
    perm, lift, clock = m.match(a, e)
    axes = m.frame(a, e, perm, lift, clock)
    assert perm == [4, 3, 2, 1, 0]
    xy, _ = m.t.preparation()
    panels = []
    for home, v, idx, map2 in [("A", a, 0, np.arange(10)), ("E", e, 3, lift)]:
        origin = m.t.HOMES[idx]
        sq = (np.square(xy - xy[origin])).sum(axis=1) * m.t.RATES[idx] ** 2
        expected = pulse(sq)
        registered = np.array([JOINT.index((i, j)) for i, j in map2[np.array(JOINT)]])
        table = pulse(v["rows"][0])[registered]
        # Calibration interval for each pulse product; propagate both signs.
        d = v["rows"][0]
        assert max(d) + m.SUM < 10 and v["radius"] < RADIUS
        assert np.max(abs(table - expected)) < 1.0e-8
        tape = np.rint(expected / (2 * EPS)) * (2 * EPS)
        ids = locate(tape, table)
        unsigned = locate(abs(tape), table, True)
        np.testing.assert_array_equal(ids, np.arange(30))
        np.testing.assert_array_equal(unsigned, np.minimum(ids, REVERSE[ids]))
        x = v["xyz"][map2]
        x = x[np.array(JOINT)]
        coords = np.stack([x[:, 0], x[:, 1], x[:, 0] - x[:, 1]])
        rows = {
            "local_homes": v["anchors"],
            "max_error_per_pair": v["radius"],
            "squared_delays": d.tolist(),
            "signed_pulses": tape.tolist(),
            "minimum_absolute_gap": float(np.diff(np.sort(abs(table[HALF]))).min()),
            "minimum_signed_gap": float(np.diff(np.sort(table)).min()),
        }
        panels.append((home, coords, ids, unsigned, rows))
    return panels, axes, clock


def check_groups(coords):
    assert sorted([SWAP] + [j for g in GROUPS for j in g]) == list(HALF)
    indices = [np.r_[g, REVERSE[list(g)]] for g in GROUPS]
    triples = np.array([p for h in combinations(indices, 3) for p in product(*h)])
    rel = coords[2]
    sv = np.linalg.svd(rel[triples] - rel[ZERO], compute_uv=False)
    pad = 4 * sqrt(3) * RADIUS
    if sv.min() <= pad:
        raise ValueError("Plane not excluded")
    gap = np.diff(np.sort(np.linalg.norm(rel[HALF], axis=-1))).min()
    assert gap > 4 * RADIUS
    return {
        "triples": len(triples),
        "smallest_singular": float(sv.min()),
        "uncertainty": pad,
        "least_range_gap": float(gap),
    }


def controls():
    # Interval replay of the four possible orders in either orientation.
    # The bounds below are rational cutoffs, independent of eigensolvers.
    from flint import acb_mat, arb, ctx

    from .strand_clock import enclose

    s, w, labels, x = apparatus()
    active = np.r_[np.flatnonzero(labels == ZERO), np.flatnonzero(labels == SWAP)]
    with ctx.workprec(160):
        U = enclose(s)
        Q = acb_mat(np.eye(len(w), dtype=int)[:, active].tolist())
        R = acb_mat(8, 8)
        for t in range(1, 7):
            Q = U * Q
            if t in RETURNS:
                mask = np.isin(
                    np.minimum(labels, REVERSE[labels]), GROUPS[RETURNS.index(t)]
                )
                A = acb_mat([v for v, ok in zip(Q.tolist(), mask, strict=True) if ok])
                R += A.transpose().conjugate() * A

        minors = []
        # Positive definiteness on all four internal orders. No calibration
        # of the phases or of the relative populations is required here.
        for j in (0, 4):
            values = []
            for n in range(1, 5):
                M = acb_mat(
                    [
                        [
                            R[h, k]
                            - (arb(241 if j == 0 else 238) / 100 if h == k else 0)
                            for k in range(j, j + n)
                        ]
                        for h in range(j, j + n)
                    ]
                )
                z = M.det()
                assert 0 in z.imag and z.real > 0
                values.append(float(z.real))
            minors.append(values)

        # Check the sharp launch, including the sign, and exhibit one
        # coherent ambiguity between opposite placements that loses the test.
        def mean(v):
            a = acb_mat([[int(r)] for r in v])
            val = (a.transpose() * R * a)[0, 0] / int(np.sum(np.array(v) ** 2))
            assert 0 in val.imag
            return val.real

        sharp = mean(np.sign(x[active]))
        assert sharp > arb(2529718) / 10**6 and sharp < arb(2529719) / 10**6

        def coherent(vector):
            a = acb_mat([[complex(r)] for r in vector])
            return ((a.transpose().conjugate() * R * a)[0, 0] / 8).real

        # A fixed vector is checked below independent of the search.
        value = coherent([1, 1, -1, -1, -1j, -1j, 1j, 1j])
        assert value < arb(17) / 10
        return {
            "words": w[active].tolist(),
            "leading_minors": minors,
            "lower_scores": [2.41, 2.38],
            "sharp_score": float(sharp),
            "negative_control": float(value),
        }


def all_triples(coords):
    # Independent exact-integer robustness check. Entries of each relative
    # point are rounded to 10^-8 in local units. With B = 10^8 times a
    # difference matrix, |det B| / ||adj B||_F is a lower singular bound.
    other = HALF[HALF != SWAP]
    ell = 10**8
    rounded = np.rint(ell * coords[2]).astype(np.int64)
    delta = (rounded - rounded[ZERO]).tolist()
    n = 0

    def wedge(u, v):
        x, y, z = u
        a, b, c = v
        return (y * c - z * b, z * a - x * c, x * b - y * a)

    for h in combinations(other, 3):
        for i, j, k in product(*[(c, REVERSE[c]) for c in h]):
            a, b, c = delta[i], delta[j], delta[k]
            adj = (wedge(b, c), wedge(c, a), wedge(a, b))
            det = sum(x * y for x, y in zip(a, adj[0], strict=True))
            if det**2 <= 20000**2 * sum(x * x for row in adj for x in row):
                raise ValueError("Unresolved relative triple")
            n += 1
    assert sqrt(3) * (4 * RADIUS + 2e-8) < 20000 / ell
    return {
        "rounded": rounded.tolist(),
        "denominator": ell,
        "all_triples": n,
        "lower_bound": 0.0002,
    }


def endpoint(P, charts, rng):
    report = {}
    # One independent terminal release per trial. Use only the magnitudes.
    # Simultaneous allowance includes a fresh direct swap and four monitored
    # events. 16 two-sided tests at family failure probability 0.01.
    epsilon = sqrt(log(2 * 16 / 0.01) / (2 * SHOTS))
    for home, coords, _, obs, rows in charts:
        counts = []
        for k, group in zip(RETURNS, GROUPS, strict=True):
            counts.append(int(rng.binomial(SHOTS, P[3 * k, np.isin(obs, group)].sum())))
        bound = (sum(counts) / SHOTS - 5 * epsilon - 2) / 3
        assert bound > 0.174
        report[home] = dict(
            **rows,
            **check_groups(coords),
            **all_triples(coords),
            hits=counts,
            bound=bound,
        )
    return report, epsilon


def branch_audit(sector, labels):
    # Enumerate all allowed coarse transitions on each layer. A swap between
    # like pairs acts inside a block, with no selection on its hidden orders.
    degrees = []
    for k, row in enumerate(sector.swaps):
        gap = abs(sector.electric - sector.electric[row])
        assert gap.max() <= 1 / 12 + 1e-14
        degrees.append(round(float(gap.max() * 108)))
    for k, l in combinations(sector.layers[1], 2):
        a, b = sector.swaps[k], sector.swaps[l]
        E = sector.electric
        np.testing.assert_array_equal(a[b], b[a])
        np.testing.assert_allclose(E[a[b]] - E[a] - E[b] + E, 0, atol=1.0e-15)
    edges = []
    for row in sector.swaps:
        step = labels[row].reshape(-1)
        f = np.array([np.unique(step[labels == i]).item() for i in range(30)])
        np.testing.assert_array_equal(f[f], np.arange(30))
        edges.append(f)
    tosses = []
    for start, end in pairwise(WITNESS):
        options = [(start, [])]
        for layer in sector.layers:
            for edge in layer:
                out = []
                for i, path in options:
                    j = edges[edge][i]
                    if j == i:
                        out.append((i, path + ["internal"]))
                    else:
                        out.extend([(j, path + ["exchange"]), (i, path + ["stay"])])
                options = out
        (path,) = [p for j, p in options if j == end]
        tosses.append(path)
    assert sum(k != "internal" for path in tosses for k in path) == 8
    assert RATE == np.pi / 4 and min(0.5, 0.5 / (1 + (1 / 24 / RATE) ** 2)) > 0.498
    return {
        "largest_gap_in_108ths": degrees,
        "contact_order": ["BC", "CD", "AB", "DE"],
        "witness": tosses,
        "analytic_lower": 0.498**8,
    }


def marked(P, charts, axes, clock, rng, err):
    sector, _, labels, x = apparatus()
    history, p = monitored(unitary(sector), labels, x, [1, 1, 1])
    stats = branch_audit(sector, labels)
    # New clocks are measured on separately terminated copies with no
    # intervening probes. Carry the timing to the same release triggers.
    timing = json.loads((HERE / "strand_clock.json").read_text())
    times = np.array(timing["consensus"][:4])
    dt = times[1:] - times[:-1, ::-1]
    assert np.min(dt) > 2.52
    counts = rng.multinomial(SHOTS, p)
    tables = []
    for home, g, ids, _, _ in charts:
        visits = g[:, ids[history]]
        triples = visits[:, :, 1:] - visits[:, :, :1]
        sv = np.linalg.svd(triples, compute_uv=False)[..., -1].min(axis=0)
        passes = sv > 4 * sqrt(3) * RADIUS
        moves = np.diff(visits, axis=2)
        speed = moves / dt.mean(axis=1)[None, None, :, None]
        pair = visits[2]
        distance = np.linalg.norm(pair, axis=-1)
        direct = pair / distance[..., None]
        tables.append((visits, speed, distance, direct, passes))
    a, b = tables
    np.testing.assert_array_equal(a[4], b[4])
    scale = clock["rate"]
    shift = np.array(clock["origin"])
    at = np.array([shift, shift, np.zeros(3)])
    poserr = np.linalg.norm(
        scale * a[0] @ axes + at[:, None, None, :] - b[0], axis=-1
    ).max()
    speederr = np.linalg.norm(scale * a[1] @ axes - b[1], axis=-1).max()
    rangeerr = abs(scale * a[2] - b[2]).max()
    direrr = np.linalg.norm(a[3] @ axes - b[3], axis=-1).max()
    assert max(poserr, speederr, rangeerr, direrr) < 1e-8
    hit = np.flatnonzero((history == WITNESS).all(axis=1)).item()
    unobserved = np.bincount(history[:, -1], p, minlength=30)
    j = int(abs(unobserved - P[9]).argmax())
    ww = sites()[:, WITNESS]
    disp = np.diff(ww, axis=1)
    det = np.linalg.det(disp)
    assert a[4][hit] and p[hit] >= stats["analytic_lower"]
    cross = history[:, 1] == SWAP
    assert abs(p[cross].sum() - P[3, SWAP]) < 1e-13

    def sample(mask):
        n = int(counts[mask].sum())
        assert abs(n / SHOTS - p[mask].sum()) < err
        return {
            "shots": n,
            "probability": float(p[mask].sum()),
            "lower": n / SHOTS - err,
        }

    # Re-express in the E,D,C material chart for direct comparison with
    # the old pilot. Use the same three timing intervals for every vector.
    return dict(
        **stats,
        maps=clock,
        marked_histories=len(history),
        certified_histories=int(a[4].sum()),
        agreement={
            "places": float(poserr),
            "velocity": float(speederr),
            "ranges": float(rangeerr),
            "bearings": float(direrr),
        },
        triple=sample(a[4]),
        swap_after_one=sample(cross),
        triple_and_swap=sample(cross & a[4]),
        early_control={
            "event": name(j),
            "with_records": float(unobserved[j]),
            "fresh": float(P[9, j]),
        },
        example=dict(
            placements=[name(i) for i in WITNESS],
            **sample(np.arange(len(history)) == hit),
            channels=["W", "V", "W minus V"],
            calibrated_places=ww.tolist(),
            determinants=det.tolist(),
            ranges=np.linalg.norm(ww[2], axis=-1).tolist(),
            clock_intervals=times.tolist(),
            gap_intervals=dt.tolist(),
            velocities=(disp / dt.mean(axis=1)[None, :, None]).tolist(),
            speed_bounds=(
                np.linalg.norm(disp, axis=-1)[:, :, None] / dt[None, :, ::-1]
            ).tolist(),
        ),
    )


def make():
    src, _ = born.archive()
    P = stops(18)
    rng = np.random.default_rng(202612161403)
    charts, axes, clock = panels()
    receivers, err = endpoint(P, charts, rng)
    law = json.loads((HERE / "strand_response.json").read_text())
    expected = law["crossing_probability"]
    assert abs(expected - P[2, SWAP]) < 1e-11
    count = int(rng.binomial(SHOTS, P[2, SWAP]))
    assert abs(count / SHOTS - expected) < err
    return {
        "source": {
            k: src[k]
            for k in ("release", "run", "seed", "manifest_sha256", "guide", "contacts")
        },
        "calibration": {
            k: digest(HERE / k)
            for k in [
                "free_pair.json",
                "drift_taps.npz",
                "strand_clock.json",
                "strand_response.json",
            ]
        },
        "scope": "2a to 2b. Simulated v4 follow-up. Two tags on the same strict release. Supplied pulse readout and calibration. No intermediate events assigned to fresh terminal releases.",
        "shots": SHOTS,
        "simultaneous_error": err,
        "receiver_error": EPS,
        "sample_time": TIME,
        "terminal_returns": RETURNS,
        "ordered_events": [name(i) for i in range(30)],
        "unsigned_groups": [[name(i) for i in z] for z in GROUPS],
        "exact_law_hits": [
            float(P[3 * t, np.r_[g, REVERSE[list(g)]]].sum())
            for t, g in zip(RETURNS, GROUPS, strict=True)
        ],
        "terminal_receivers": receivers,
        "unknown_orders": controls(),
        "exchange_at_second_write": {
            "prediction": expected,
            "law": float(P[2, SWAP]),
            "measured": count / SHOTS,
            "counts": count,
        },
        "records": marked(P, charts, axes, clock, rng, err),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
