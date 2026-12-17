"""Strict ABCDE release. Convert one unmarked endpoint history to remote readings."""

import json
from itertools import combinations, permutations
from math import exp

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from . import born
from .registration import HERE, digest

ORD = tuple(permutations(range(5), 2))
SIZE = 144
LOCAL = HERE / "birth_beat_signs.json"
HELD = HERE / "birth_colour_signs.json"


def bridge(source):
    totals = []
    for i in range(1, 5):
        k = sum(row[7].bit_count() for row in source["rows"][i:])
        assert k == 2 * (4 - i) + 1
        totals.append(k)
    return totals


def panels():
    source, trials = born.archive()
    local = json.loads(LOCAL.read_bytes())
    assert local["pair_sha256"] == digest(HERE / "free_pair.json")
    assert local["opening_sha256"] == trials["opening_sha256"]
    assert local["shots"] == 2**48
    assert trials["schedule"] == [[1], [0, 2], [3]]
    for k in ["release", "run", "guide", "manifest_sha256"]:
        assert local[k] == source[k]
    return source, trials, local


def transfer(schedule):
    # Full sector on the four certified bridges, without choosing a launch.
    X = acb_mat(np.eye(20, dtype=int).tolist())
    for active in schedule:
        H = acb_mat(20, 20)
        for r, pair in enumerate(ORD):
            flux = [k - int(pair[0] < k) - 4 * int(pair[1] < k) for k in range(1, 5)]
            H[r, r] = acb(0, -arb(sum(j * j for j in flux)) / 108)
            for k in active:
                q = tuple(x + (x == k) - (x == k + 1) for x in pair)
                j = ORD.index(q)
                if r != j:
                    H[r, r] -= acb(0, arb.pi() / 4)
                    H[r, j] += acb(0, arb.pi() / 4)
        X = H.exp() * X
    return X


def series(U):
    # Balanced products keep the interval radii small.
    steps = [acb_mat(np.eye(20, dtype=int).tolist()), U]
    for n in range(2, SIZE):
        steps.append(steps[n // 2] * steps[n - n // 2])
    return [s.tolist() for s in steps]


def feature(M):
    # One real coefficient per independent component, in a fixed basis.
    return [M[i, i].real for i in range(20)] + [
        q for i, j in combinations(range(20), 2) for q in (M[i, j].real, M[i, j].imag)
    ]


def effect(rows):
    R = acb_mat(rows)
    return feature(R.conjugate().transpose() * R)


def tag(records, start):
    scans = {z["tag"]: np.array(z["colour"]) / 2**48 for z in records}
    p = scans[start][:SIZE]
    assert p[0] == 1
    matches = {}
    gaps = []
    for name, q in scans.items():
        d = abs(p - q[0])
        [k] = np.flatnonzero(d < 4.2e-7)
        matches[int(k)] = int(name)
        gaps.append(float(np.sort(d)[1]))
    assert len(matches) == len(records) == 8
    return p, sorted(matches.items()), min(gaps)


def infer(records, start, site, steps, geometry):
    reference, tags, margin = tag(records, start)
    keep = [k for k, pair in enumerate(ORD) if site not in pair]
    assert len(keep) == 12
    features = [effect([s[i] for i in keep]) for s in steps]
    indices = keep + [
        q
        for k, (i, j) in enumerate(combinations(range(20), 2))
        if i in keep and j in keep
        for q in (20 + 2 * k, 21 + 2 * k)
    ]

    def compress(table):
        return arb_mat([[r[k] for k in indices] for r in table])

    inverse = compress(features).inv()
    # Every target has an exact real score on 144 endpoint readings.
    target = []
    for n, _ in tags:
        target.extend(effect([r]) for r in steps[n])
    odd = [
        [
            steps[0][ORD.index((1, 2))][k] - steps[0][ORD.index((2, 1))][k]
            for k in range(20)
        ]
    ]
    target.append([z / 2 for z in effect(odd)])
    # Include the calibrated geometric coordinates as direct effects.
    G = arb_mat(geometry.T.tolist())
    for n in range(8):
        target.extend((G * arb_mat(target[20 * n : 20 * n + 20])).tolist())
    S = compress(target) * inverse
    residual = (S * arb_mat(features) - arb_mat(target)).tolist()
    # An explicit Frobenius bound covers all unobserved coherences
    # outside the compressed 12 by 12 block.
    outside = [
        (sum(t * t for t in r[:20]) + 2 * sum(t * t for t in r[20:])).sqrt().upper()
        for r in residual
    ]
    assert max(outside[:161]) < 80 and max(outside[161:]) < 38
    exact = S.tolist()
    assert all(v.rad() < 1e-16 for row in exact for v in row)
    mass = max(sum(abs(v) for v in row).upper() for row in exact)
    assert mass < 1430
    assert max(sum(abs(v) for v in row).upper() for row in exact[161:]) < 651
    # No ordering of middle visits or interior reports used in the fit.
    forecast = np.array(
        [
            float(row[0])
            for row in (S * arb_mat([[float(p)] for p in reference])).tolist()
        ]
    )
    scores = np.array([[float(q) for q in row] for row in exact])
    predicted = forecast[:160].reshape(8, 20)
    # The last prefix entry matters for at least one actual target.
    k = int(np.argmax(abs(scores[:160, -1])))
    assert abs(exact[k][-1]) > 1
    means = forecast[161:].reshape(8, 3)
    np.testing.assert_allclose(means, predicted @ geometry, atol=1e-12)
    small = np.linalg.svd(np.diff(means, axis=0), compute_uv=False)[-1]
    assert small > 0.172
    return {
        "tags": tags,
        "nearest_wrong_tag_gap": margin,
        "interval_inverse_dimension": SIZE,
        "score_max_l1": float(mass),
        "last_score": {
            "tag": tags[k // 20][1],
            "upper_lower": ORD[k % 20],
            "coefficient": float(scores[k, -1]),
        },
        "ordered": predicted.round(11).tolist(),
        "odd_BC": float(forecast[160]),
        "leakage_norm_max": [float(max(outside[:161])), float(max(outside[161:]))],
        "mean_centre_and_size": means.round(11).tolist(),
        "least_difference_singular": float(small),
    }


def control(trial, local):
    # Both interventions are already in free_pair. No new launch.
    q = trial["stops"][6]
    assert q["write"] == 6 and trial["upper_lower"] == [list(x) for x in ORD]
    out = []
    for site, panel in zip((0, 4), local["panels"], strict=True):
        answers = {}
        for arm in born.ARMS:
            answers[arm] = sum(
                z
                for z, pair in zip(q[arm]["flux"], ORD, strict=True)
                if site not in pair
            )
        obs = (
            next(
                z["colour"][2]
                for z in panel["records"]
                if z["tag"] == local["reference_tag"]
            )
            / local["shots"]
        )
        assert abs(obs - answers["birth"]) < 2.1e-7
        assert (
            min(abs(obs - answers[k]) for k in ("marked_order", "watched_sites")) > 0.01
        )
        out.append({"home": panel["home"], "observed": obs, **answers})
    return out


def electric(results, trials):
    # The registered comparison at both ends of the middle link is
    # reconstructed independently of the held 20-way comparison.
    signs = np.array(trials["electric_both_ends"], int)[:, 1]
    assert np.all(signs.sum(1) == 0)
    np.testing.assert_array_equal(
        signs[:, 0], [2 - int(i < 2) - 4 * int(j < 2) for i, j in ORD]
    )
    response = signs[:, 0]
    held = [
        float(response @ np.array(trials["stops"][3 * n]["birth"]["flux"]))
        for n in (2, 4)
    ]
    answers = []
    for row in results:
        idx = [n for n, _ in row["tags"]]
        q = [float(response @ np.array(row["ordered"][idx.index(n)])) for n in (2, 4)]
        assert np.max(np.abs(np.array(q) - held)) < 0.00005
        answers.append({"home": row["home"], "BC": q, "net_A_B_to_C_D_E": q[0] - q[1]})
    return {
        "cycles": [2, 4],
        "held_both_end_flux_means": held,
        "readings": answers,
        "each_error": float(sum(abs(response)) * 0.00076),
    }


def check(results, local):
    data = json.loads(HELD.read_bytes())
    assert data["pair_clock_source_sha256"] == digest(LOCAL)
    assert data["shots"] == 2**52
    assert data["positions"] == [list(x) for x in ORD]
    table = {z["tag"]: np.array(z["ordered"]) / data["shots"] for z in data["check"]}
    panels = []
    internal = []
    db, bd = ORD.index((3, 1)), ORD.index((1, 3))
    for row in results:
        observed = np.stack([table[t] for _, t in row["tags"]])
        err = np.max(abs(np.asarray(row["ordered"]) - observed))
        assert err < 5e-6 and abs(row["odd_BC"] - 1) < 5e-6
        panels.append(float(err))
        k = next(i for i, (n, t) in enumerate(row["tags"]) if n == 4 and t == 31)
        pred = np.array(row["ordered"])[k, [db, bd]]
        assert pred[0] - pred[1] > 0.082
        internal.append(
            {
                "home": row["home"],
                "DB_BD": pred.tolist(),
                "held": observed[k, [db, bd]].tolist(),
            }
        )
    # Simultaneous binomial and multinomial coordinate bounds.
    failure = 2 * 700 * exp(-2 * local["shots"] * (2e-7) ** 2) + 2 * exp(
        -local["shots"] * 1e-13
    )
    assert failure < 3e-7
    # Allow rounding to eleven decimal places in the simulated shot law.
    miss = 5.2e-12
    assert 2 * miss**0.5 + miss < 4.6e-6
    assert 1431 * 2.1e-7 + 80 * 4.6e-6 < 0.00076
    assert 651 * 2.1e-7 + 38 * 4.6e-6 < 0.0004
    return {
        "held_max_errors": panels,
        "cycle_four_internal_pair": internal,
        "failure_bound": failure,
        "release_miss_upper": miss,
        "rate_allowance": 0.00076,
        "mean_coordinate_allowance": 0.0004,
    }


def report():
    src, trials, local = panels()
    pilots = born.pilots(src, trials)[0]
    table, _ = born.receiver_frame(pilots, (0, 1, 2))
    geometry = np.array(
        [
            np.r_[(table[a] + table[b]) / 2, np.linalg.norm(table[a] - table[b]) / 2]
            for a, b in ORD
        ]
    )
    assert abs(geometry).max() < 4
    results = []
    with ctx.workprec(192):
        U = transfer(trials["schedule"])
        steps = series(U)
        for site, panel in zip((0, 4), local["panels"], strict=True):
            assert panel["home"] == src["guide"][site]
            q = infer(panel["records"], local["reference_tag"], site, steps, geometry)
            results.append({"home": panel["home"], **q})
    assert results[0]["tags"] == results[1]["tags"]
    return {
        "source": {
            k: src[k] for k in ("release", "run", "seed", "manifest_sha256", "guide")
        },
        "local_sha256": digest(LOCAL),
        "held_sha256": digest(HELD),
        "question": "2a and 2b. Simulated unmarked endpoint counts. Continuation calibrated by the registered visits.",
        "suffix_offers": bridge(src),
        "order": ORD,
        "panels": results,
        "check": check(results, local),
        "control_after_two_cycles": control(trials, local),
        "middle_electric": electric(results, trials),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
