"""Independent reductions from paid-energy, calibration, geometric and challenge counts."""

import json
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import xlogy
from scipy.stats import beta


def read(path):
    return json.loads(path.read_bytes())


def entropy(counts):
    p = np.asarray(counts, dtype=float)
    p /= p.sum()
    return float(-xlogy(p, p).sum())


def information(counts):
    p = np.asarray(counts, dtype=float)
    return entropy(p.sum(axis=0)) + entropy(p.sum(axis=1)) - entropy(p.flatten())


def calibration(port, exposures, bank):
    counts = np.array([s["cartesian_standards"] for s in port["seams"]])
    assert (counts.sum(axis=-1) == exposures).all()
    # E[K] for opposite Cartesian standards differs by the corresponding normal.
    normals = np.diff((counts @ np.arange(3)) / exposures, axis=2).squeeze(2)
    inverse = np.linalg.pinv(normals)
    m = np.r_[1.0, -(inverse.T @ inverse).ravel() / bank**2]
    sigma = np.linalg.svd(normals, compute_uv=False)[-1]
    eta = (
        math.sqrt(15) * 4 * math.sqrt(math.log(240 / 0.01) / (2 * exposures))
    ) / sigma
    u = 2 * eta + eta**2
    v = 4 / bank * np.sum(inverse**2)
    return m, sigma, u, 2 * (1 + eta) ** 2 * v + v**2


def measure_overlap(path):
    data = read(path / "calorimetry.json")
    n = data["n"]
    prices = np.sort(-np.array(data["source_price_interval"]))
    results = []
    for lab in data["labs"]:
        params = [
            calibration(
                port, lab["calibration"]["ordinary_contacts_per_standard"], data["bank"]
            )
            for port in lab["calibration"]["ports"]
        ]
        (wa, sa, ua, ca), (wb, sb, ub, cb) = params
        bias = ua + ub + ua * ub
        var = 2 * (
            (1 + 2 * bias) ** 2 / 4
            + ca * (2 / 3 + 2 * ub + ub**2)
            + cb * (1 / 3 + 2 * ua + ua**2)
            + ca * cb
        )
        logrisk = math.log(8 / 0.01)
        a = math.sqrt(2 * logrisk / (n * var))
        epochs = []
        for i, comp in enumerate(lab["comparison"]):
            lo, hi = [
                np.asarray(arm[i]["integer_cross_moments"]) for arm in lab["arms"]
            ]
            delta = wa @ ((lo - hi) / n) @ wb
            histogram = np.asarray(comp["binned_score_difference"])
            counts = histogram[:, 1]
            assert counts.sum() == n

            def score(mu, edge):
                y = a * ((histogram[:, 0] + edge) / 1024 - mu)
                return np.dot(counts, np.sign(y) * np.log1p(np.abs(y) + y**2 / 2))

            margin = logrisk + n * var * a * a / 2
            left = brentq(lambda m: score(m, 0) - margin, -8, 8) - 2 * bias
            right = brentq(lambda m: score(m, 1) + margin, -8, 8) + 2 * bias
            coincidences = [
                int(
                    np.asarray(arm[i]["single_original_clock_joint_sinks"]["retained"])[
                        :, 1, 1
                    ].sum()
                )
                for arm in lab["arms"]
            ]
            epochs.append(
                dict(
                    unpriced=delta,
                    nats=delta * np.mean(prices),
                    interval=[prices[0] * left, prices[1] * right],
                    coincidences=coincidences,
                )
            )
        assert epochs[1]["interval"][0] > 0
        results.append(dict(min_frame_singular_values=[sa, sb], epochs=epochs))
    return results


def paid_and_radar(path):
    data = read(path / "paid-energy.json")
    price = np.asarray(data["positive_local_prices"])
    levels = ((0, 1), (0, 2), (1, 1), (1, 2))
    n = data["n"]
    heat = {}
    for gate in ("always", "both_middle", "middle_circular", "separate"):
        sinks = []
        for arm in data["labs"][1]["arms"]:
            pair = np.zeros(2, dtype=np.int64)
            num = 0
            for word in arm["word_disposition"]:
                for group in word["tag_splits"]:
                    inst = group["instruments"][gate]
                    for event, count in inst["two_sign_source_sink_counts"]:
                        endpoints = np.asarray(divmod(event, 18))
                        k = endpoints % 3
                        assert (
                            tuple((endpoints % 9) // 3 + k)
                            == levels[word["source_word"]]
                        )
                        assert inst["open"] or k.sum() == 0
                        pair += k * count
                        num += count
            assert num == n
            sinks.append(pair)
        separate_price = np.dot(sinks[1] - sinks[0], price) / n
        heat[gate] = dict(
            sink_by_port=np.array(sinks).tolist(),
            difference_each_local_price=separate_price,
            difference_common_mean_price=sum(sinks[1] - sinks[0]) * price.mean() / n,
        )
    assert (
        heat["both_middle"]["difference_each_local_price"]
        < 0
        < heat["middle_circular"]["difference_each_local_price"]
    )
    radar = read(path / "geometry-and-energy.json")
    n = radar["opportunities_per_edge"]
    channels, pair_energy = [], []
    for cfg in radar["labs"][1]["arms"][1]:
        counts = np.asarray(
            [x["word_switch_comparison_reference"] for x in cfg["edges"]]
        )
        assert (counts.sum(axis=(1, 2, 3, 4)) == n).all()
        channels.append(
            np.stack(
                (
                    counts[:, :, :, 1, :].sum(axis=(1, 2, 3)),
                    counts[:, :, :, :, 1].sum(axis=(1, 2, 3)),
                )
            )
        )
        joint = np.array(cfg["source_edge_joint_word_switch_signs_sink_levels"])
        marginal = joint.reshape((-1, 3, 3)).sum(axis=0)
        assert marginal.sum() == n
        pair_energy.append(
            float(np.sum(marginal * np.add.outer(np.arange(3), np.arange(3))) / n)
        )
    # Separate simultaneous exact Clopper-Pearson bounds; inference is conditional on homothety.
    tail = 0.01 / (2 * radar["risk_family"])
    k0, k1 = channels

    def bounds(k):
        return beta.ppf(tail, k, n - k + 1), beta.isf(tail, k + 1, n - k)

    l0, u0 = bounds(k0)
    l1, u1 = bounds(k1)
    limits = np.column_stack(((l0 / u1).max(axis=1) ** 3, (u0 / l1).min(axis=1) ** 3))
    assert (
        limits[0, 0] > limits[1, 1]
        and limits[0, 0] < 2 < limits[0, 1]
        and limits[1, 0] < 1 < limits[1, 1]
    )
    # Positive energies E=1±(V−1)(V−2) give identical energies at V=1,2.
    pressure_at_two = [-1, 1]
    active = [0.5 + 3 * p for p in pressure_at_two]
    return dict(
        held_paid=heat,
        held_homothetic_volumes=limits.tolist(),
        held_unchanged_heat=pair_energy,
        same_endpoint_E_distinct_active_at_2=active,
    )


def assess_capacity(path):
    d = read(path / "capacity.json")

    def site_info(s):
        accepted = np.array(s["accept_by_challenge"])
        return information(
            np.column_stack((accepted, d["blocks_per_challenge"] - accepted))
        )

    def panel(p):
        sites = p["source_counts"]
        return sum(entropy(s["six"]) for s in sites), sum(site_info(s) for s in sites)

    tab = {p["t"]: panel(p) for p in d["panels"] if p["name"] == "fixed_volume"}
    change = np.array(tab[1 / 32]) - tab[-1 / 32]
    traces = [
        int((np.array(row["marks"]) < d["threshold"]).sum())
        if row["x"] == row["z"]
        else int((np.array(row["marks"]) >= d["threshold"]).sum())
        for site in d["block_traces"]
        for row in site
    ]
    assert sum(traces) == 1536
    joints = read(path / "joint.json")["arms"]
    challenge_information = [information(v["challenge_answers"]) for v in joints]
    material_entropy = [entropy(v["material36"]) for v in joints]
    shuffled = [information(v["permuted"]) for v in joints]
    time = read(path / "time.json")
    observed = {}
    for r in time["rows"]:
        if r["source"] == "ordinary":
            nats = sum(
                information(np.asarray(s["audit_xzy"]).sum(axis=1)) for s in r["sites"]
            )
            observed[r["assignment"]] = nats
    mov = read(path / "transport.json")
    far = [r["epochs"]["12"]["orthogonal_to_quiet"][3] for r in mov["arms"]]
    sector = [r["epochs"]["12"]["first_sector"][3] for r in mov["arms"]]
    assert abs(change.sum()) < 0.007203 and far == [0, 5759] and sector == [0, 0]
    # A rank-one coherent state and a maximally mixed state have the same sector odds;
    # the ideal challenge capacity cannot specify ordinary energy, entropy, or spatial area.
    psi = np.ones(6) / math.sqrt(6)
    rho = np.outer(psi, psi)
    odds = [np.trace(rho[:3, :3]), 0.5]
    entropies = [entropy(np.maximum(0, np.linalg.eigvalsh(rho))), math.log(6)]
    return dict(
        material_and_information_by_transfer={
            str(t): list(v) for t, v in sorted(tab.items())
        },
        held_changes=change.tolist(),
        sum_change=float(change.sum()),
        traces_right=sum(traces),
        paired_challenge_difference=challenge_information[1] - challenge_information[0],
        paired_material_difference=material_entropy[1] - material_entropy[0],
        correlated_after_permutation_change=shuffled[1] - shuffled[0],
        same_cut_and_duration=observed,
        far_disturbance=far,
        far_sector=sector,
        equal_sector_odds_cases=odds,
        coherent_and_mixed_material_entropy=entropies,
    )
