"""Infer all ten net transported charges from exterior visits on independent copies."""

import argparse
import json
from math import exp
from operator import index

import numpy as np
import sympy as sy

from ..patch_transfer import transfer
from .rail_charge_map import Reader
from .rail_collar import HERE, LABELS, SCALE, Cut, digest
from .rail_motion import BASIS, FAILURE, calibrate, read, secant
from .rail_reconstruction import gram

SEED = 202612161831
SHOTS = 2**25
TOL = 1 / 2000
TRIPLE = [0, 1, 4]


def tree(c):
    """Path matrix is negative on the subtree, incidence positive at destination."""
    incidence = np.zeros((10, 11), dtype=np.int64)
    for k, (a, b, *_) in enumerate(c.tree):
        incidence[k, a] = -1
        incidence[k, b] = 1
    paths = np.array(-c.paths, np.int64)
    assert np.array_equal(incidence @ paths, np.eye(10))
    assert np.array_equal(
        paths @ incidence, np.eye(11) - np.ones((11, 1)) @ np.eye(11)[:1]
    )
    return paths, incidence


def net(count, paths, incidence):
    change = np.diff(count, axis=0)
    if (change.sum(axis=1) != 0).any():
        raise ValueError("Net transport requires a conserved total")
    flow = change @ paths
    assert np.array_equal(flow @ incidence, change)
    return flow


def predict_taps(c, ref):
    """For the unmasked reference, both outward values vanish for the first two visits."""
    rows = {}
    for panel, entry in ref["panels"].items():
        d = tuple(entry["tap"])
        i, j = [c.graph.index[x] for x in [d, d[::-1]]]
        assert i < 6 and 6 <= j < 17 and d not in c.edges and d[::-1] not in c.edges
        rows[panel] = []
        for home in range(11):
            m = (c.inc * c.paths.T)[:, home]
            z = c.forecast(m, sy.zeros(36, 1), all_through_three=True)
            values = [
                index(round(ref["den"] * sum((z[i, k] - z[j, k]) for k in range(n))))
                for n in (1, 2, 3)
            ]
            rows[panel].append(values)
        assert rows[panel] == entry["held"]
        assert len({r[-1] for r in rows[panel]}) == 11
    return rows


def shots(reader, panel, laws, rng):
    """Each arm uses a different integral mask on each terminal stop. Count in exterior bins."""
    c = reader.cut
    view = c.views[panel]
    order = rng.permutation(11)
    lookup = {int(w % reader.d): i for i, w in enumerate(reader.home)}
    assert len(lookup) == 11
    counts = []
    records = []
    for stop, law in enumerate(laws):
        turns = sy.Matrix(rng.integers(-37, 38, size=17))
        key = []
        for j in order:
            e = c.opening(sy.eye(11)[:, int(j)], turns)
            packet = c.surface(c.follow(e)[:3], SCALE)[panel]
            curl = view.invert(packet, round_curls=True)
            key.append(reader.residue(curl))
        assert len(set(key)) == 11
        sample = rng.multinomial(SHOTS, law[order] / law.sum())
        bins = sorted(zip(key, map(int, sample), strict=True))
        count = np.zeros(11, dtype=np.int64)
        for k, n in bins:
            count[lookup[k]] += n
        assert count.sum() == SHOTS
        counts.append(count)
        records.append({"stop": stop, "turns": list(map(int, turns)), "bins": bins})
    return np.stack(counts), records


def rank_margin(count, G):
    """Exact lower bound on the least singular value from the selected Gram minors."""
    U = sy.Matrix(np.diff(count[::5], axis=0)[TRIPLE, :]) / SHOTS
    S = (U * G * U.T).applyfunc(sy.expand)
    # s1*s2 <= tr(S)/2. Compare the square over Q(sqrt(5)).
    threshold = sy.Rational(49, 1000)
    gap = sy.expand(4 * S.det() - threshold**2 * S.trace() ** 2)
    if gap.is_positive is not True:
        raise ValueError("Three-dimensional motion unresolved")
    return str(gap)


def analyse(reader, name, count, ref, clock, taps):
    c = reader.cut
    P, B = tree(c)
    flow = net(count, P, B)
    predicted = flow / SHOTS
    forbidden = np.array(
        [[i not in reader.groups[t % 5] for i in range(10)] for t in range(30)]
    )
    quiet = float(abs(predicted[forbidden]).max())
    wrong = float(abs(predicted[np.roll(forbidden, 1, axis=0)]).max())
    assert quiet <= 2 * TOL and wrong > 0.49
    sign = 1 if name == "P" else -1
    rec = ref["panels"][name]
    # The receiving frames come from polarization and matching references alone.
    G, _ = gram(rec["trits"], sign, c.tree)
    chart = calibrate(name, c.homes, c.tree, rec)
    x = np.asarray(chart["positions"])
    np.testing.assert_allclose(
        (x - x[0]) @ (x - x[0]).T, np.asarray(G.evalf(), float), atol=1e-12, rtol=0
    )
    assert np.linalg.norm(np.ptp(x, axis=0)) < 6
    radius = 6 * TOL
    gap = rank_margin(count, G)
    means = count / SHOTS @ x
    displacement = predicted @ (B @ x)
    np.testing.assert_allclose(displacement, np.diff(means, axis=0), atol=1e-13, rtol=0)
    # Hold out the existing unmasked third-write counts from both the inverse and the trajectories.
    calibration = {row[-1]: i for i, row in enumerate(taps[name])}
    observed = np.zeros((7, 11), dtype=np.int64)
    for t, bins in enumerate(rec["trials"][:7]):
        for b, n in bins:
            observed[t, calibration[b]] += n
    assert np.all(observed.sum(axis=1) == ref["shots"])
    miss = float(abs(count[::5] / SHOTS - observed / ref["shots"]).max())
    assert miss < 2 * TOL
    dates = clock["panels"][name]["times"]
    secants = [
        secant(means[5 * t], means[5 * t + 5], dates[t], dates[t + 1], radius)
        for t in range(6)
    ]
    return {
        "positions": x.tolist(),
        "anchors": BASIS[name],
        "mean_positions": means.tolist(),
        "net_numerators": flow.tolist(),
        "rank_exact_margin": gap,
        "clock_intervals": dates[:7],
        "velocity_per_full_return": secants,
        "inactive_max": quiet,
        "shifted_schedule_max": wrong,
        "held_tap_max_error": miss,
    }


def shared(p, q):
    a, b = np.array(p["positions"]), np.array(q["positions"])
    i, *j = BASIS["P"]
    W = np.linalg.solve(a[j] - a[i], b[j] - b[i])
    origin = b[i] - a[i] @ W
    np.testing.assert_allclose(W @ W.T, np.eye(3), atol=1e-12, rtol=0)
    np.testing.assert_allclose(a @ W + origin, b, atol=1e-12, rtol=0)
    err = np.array(p["mean_positions"]) @ W + origin - np.array(q["mean_positions"])
    diff = (np.array(p["net_numerators"]) - np.array(q["net_numerators"])) / SHOTS
    assert np.linalg.norm(err, axis=1).max() <= 12 * TOL and abs(diff).max() <= 4 * TOL
    speeds = []
    for ap, aq in zip(
        p["velocity_per_full_return"], q["velocity_per_full_return"], strict=True
    ):
        v = [max(ap["speed"][0], aq["speed"][0]), min(ap["speed"][1], aq["speed"][1])]
        assert 0 < v[0] <= v[1]
        speeds.append(v)
    return {
        "orthogonal": W.tolist(),
        "translation": origin.tolist(),
        "mean_miss": float(np.linalg.norm(err, axis=1).max()),
        "maximum_net_difference": float(abs(diff).max()),
        "speed_intersections": speeds,
    }


def make(mount=False):
    c = Cut(mount)
    r = Reader(c)
    ref = read("rail_signals")
    dates = read("rail_clock")
    assert ref["guide"] == c.homes == dates["source"]["guide"]
    assert dates["inputs"]["rail_signals.json"] == c.meta["inputs"]["rail_signals.json"]
    a, b, u, tag = transfer.sources()
    assert u["manifest_sha256"] == c.meta["manifest_sha256"] and b["edges"] == c.tree
    assert u["signals_sha256"] == c.meta["inputs"]["rail_signals.json"]
    assert [a["homes"][j] for j in LABELS] == c.homes
    assert [[r.name(i) for i in g] for g in r.groups] == tag["schedule"]
    c.meta["inputs"].update(
        {
            f: digest(HERE / f)
            for f in [
                "rail_clock.json",
                "rail_collar.json",
                "rail_charge_map.json",
                "../patch_transfer/transfer.py",
            ]
        }
    )
    laws = transfer.replay(a, b, tag)[0][0]
    taps = predict_taps(c, ref)
    arms = {}
    rng = np.random.default_rng(SEED)
    for key, name in [("left", "P"), ("right", "Q")]:
        count, records = shots(r, key, laws, rng)
        arms[name] = dict(
            panel=key, records=records, **analyse(r, name, count, ref, dates, taps)
        )
    # At each stop take the eleven indicators, ten subtree sums and three
    # coordinate readings scaled to unit range. Add the two held comparisons.
    comparisons = 2 * 31 * (11 + 10 + 3) + 2 * 7 * 11
    assert ref["shots"] >= SHOTS
    risk = (
        2 * comparisons * exp(-2 * SHOTS * TOL**2)
        + 2 * FAILURE
        + dates["failure_upper"]
    )
    assert risk < 0.002
    return {
        "scope": "2a and 2b. Simulated unmonitored release at G. Independent stop copies, aggregate counts, common calibrated material axes and selected modular clock.",
        "source": c.meta,
        "seed": SEED,
        "copies_per_stop": SHOTS,
        "order": LABELS,
        "edge_order": [r.name(i) for i in range(10)],
        "contact_order": tag["schedule"],
        "predicted_unmasked_taps": taps,
        "simultaneous_risk": risk,
        "unit_margin": TOL,
        "selected_displacements": TRIPLE,
        "empirical_min_singular_lower": 0.049,
        "population_min_singular_lower": 0.038,
        "panels": arms,
        "consensus": shared(arms["P"], arms["Q"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
