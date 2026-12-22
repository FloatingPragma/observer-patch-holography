"""Read the ordinary modular score from label-calibrated native transmitted settings."""

import argparse
import json
import math

import numpy as np

from transmission import (
    AXES,
    B,
    HERE,
    S,
    STEP,
    collect_topology,
    interval,
    law,
    material,
    nat_matrix,
    probabilities,
    readout_basis,
    source,
)

NREF = 2**34
N = 2**36
SEED = 261129263


def launch(rng, rho, probes, weights, ops):
    # Each announced beam label is prepared pure throughout both outside BB registers.
    # The inter-port bank and delivered exterior reader use further copies of that recipe.
    joint = []
    for q, line in zip(weights, probes):
        _, raw, g = probabilities(rho, line)
        needed = law.probability(rho, line)
        np.testing.assert_allclose(g, (1 - needed) / 2, rtol=0, atol=3e-15)
        vis = 1 - law.probability(law.channel(ops, line), line)
        assert abs(1 - law.probability(law.channel(law.SECTORS, line), line)) < 2e-15
        joint.append(q * np.array([1 - g, g * (1 - vis), g * vis]))
    joint = np.clip(np.array(joint), 0, 1)
    counts = rng.multinomial(N, (joint / joint.sum()).ravel()).reshape(6, 3)
    observed = int(counts[:, 1:].sum())
    return dict(
        recipe_by_idle_active_quiet_active_deflected=counts.tolist(),
        trials=N,
        pulses=observed,
        deflections=int(counts[:, 2].sum()),
        pulse_interval=interval(observed, N),
        measured=observed / N,
        exact=float(joint[:, 1:].sum()),
        min_pure_control_visibility=min(
            1 - law.probability(law.channel(ops, line), line) for line in probes
        ),
    )


def chart(owner, port, family, t):
    if port != owner:
        return material(port, S, B)
    original = source(family, t)
    if port == 0:
        return original
    # Transfer the six spectral probabilities to the port's own registered axes.
    s0 = np.array([law.probability(original, x) for x in readout_basis(AXES[0])])
    return sum(a * b for a, b in zip(s0, readout_basis(AXES[port])))


def interior_check(cell, edges, weights, family, t):
    # The addressed interior recipient on (0,1) starts ordinary. Its changing
    # neighbour participates fully in the native AA/BB/AB calculation.
    a = chart(1, 0, family, t)
    b = chart(1, 1, family, t)
    _, raw, g = probabilities(a, b)
    gate = next(v for v in edges if v["port"] == 0)
    endpoint = []
    for pivot in (0, 1):
        op = law.seam_kraus((0, 1), math.sqrt(2) if pivot else 0)
        at = law.channel(op, a)
        carried = [law.channel(op, x) for x in readout_basis(AXES[0])]
        expected = sum(w * probabilities(at, u)[2] for w, u in zip(weights, carried))
        endpoint.append(float(expected))
    assert abs(endpoint[0] - endpoint[1]) < 1e-14
    replay = np.random.default_rng(SEED + 800 + int(t / STEP) + int(20 * weights[0]))
    both = np.array(
        [
            [(1 - g) * (1 - endpoint[0]), (1 - g) * endpoint[0]],
            [g * (1 - endpoint[1]), g * endpoint[1]],
        ]
    )
    observed = replay.multinomial(N, both.ravel()).reshape(2, 2)
    ci = interval(int(observed[:, 1].sum()), N)
    assert ci[0] < endpoint[0] < ci[1]
    return dict(
        port=gate["port"],
        internal_raw_triple=raw.tolist(),
        internal_activation=g,
        conditional_boundary_pulse=endpoint,
        measured_inside_setting_by_external_pulse=observed.tolist(),
        measured_boundary_pulse_interval=ci,
        unconditional_boundary_pulse=(1 - g) * endpoint[0] + g * endpoint[1],
    )


def process(rng, cell, edges, weights, family, t, owner):
    out = []
    for edge in edges:
        port = edge["port"]
        rho = chart(owner, port, family, t)
        bases = readout_basis(AXES[port])
        out.append(launch(rng, rho, bases, weights, nat_matrix(cell, edge)))
    return dict(
        gateways=out,
        measured=sum(v["measured"] for v in out),
        exact=sum(v["exact"] for v in out),
        bounds=np.sum([v["pulse_interval"] for v in out], axis=0).tolist(),
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    rng = np.random.default_rng(SEED)
    cell, edges, _, _ = collect_topology()
    ordinary = material(0, S, B)
    base = np.array([law.probability(ordinary, p) for p in readout_basis(AXES[0])])
    cal = rng.multinomial(NREF, base)
    k = -np.log(cal / NREF)
    kb = np.array([[-math.log(z) for z in reversed(interval(n, NREF))] for n in cal])
    z = sum(k)
    err = max(np.max(abs(k - kb[:, 0])), np.max(abs(k - kb[:, 1])))
    weights = k / z
    geometry = json.loads((HERE / "transmissions.json").read_bytes())["spectra"][
        "same_admixture"
    ]["arms"]["0"]["geometry"]
    area = geometry["cross_bank_radar"][0]
    out = {}
    for scheme, beam in (
        ("ordinary_modular", weights),
        ("uniform_sharp", np.ones(6) / 6),
    ):
        zero = process(rng, cell, edges, beam, "same_admixture", 0, 0)
        kappa = area / zero["measured"]
        # Both multipliers are measured before a held outcome is considered.
        price = 2 * z / kappa
        families = {}
        for owner, family in (
            (0, "same_admixture"),
            (0, "opposite_admixtures"),
            (1, "same_admixture"),
        ):
            members = {}
            for t in (-STEP, 0, STEP):
                m = process(rng, cell, edges, beam, family, t, owner)
                pop = np.array(
                    [
                        law.probability(source(family, t), p)
                        for p in readout_basis(AXES[0])
                    ]
                )
                entropy = -pop @ np.log(pop)
                divergence = pop @ np.log(pop / base)
                m.update(
                    entropy=float(entropy),
                    relative_entropy=float(divergence),
                    region_modular_score=float(-pop @ np.log(base)),
                    analytic_finite_ceiling_residual=float(
                        entropy
                        + base @ np.log(base)
                        + 2 * z * (m["exact"] - zero["exact"])
                    ),
                )
                if owner == 1:
                    m["one_internal_repair"] = interior_check(
                        cell, edges, beam, family, t
                    )
                members[str(t)] = m
            plus, minus = members[str(STEP)], members[str(-STEP)]
            span = 2 * float(STEP)
            sx = (plus["region_modular_score"] - minus["region_modular_score"]) / span
            measured = -2 * z * (plus["measured"] - minus["measured"]) / span
            # Bound the reference-calibration contribution to any two probabilities.
            bounds = [
                -2 * z * (plus["bounds"][1 - j] - minus["bounds"][j]) / span
                + (-1 if j == 0 else 1) * 2 * err / span
                for j in (0, 1)
            ]
            if scheme == "ordinary_modular" and owner == 0:
                assert bounds[0] < sx < bounds[1]
                for m in members.values():
                    assert (
                        abs(
                            m["analytic_finite_ceiling_residual"]
                            + m["relative_entropy"]
                        )
                        <= 2 * err
                    )
            if owner == 1 or scheme == "uniform_sharp":
                assert abs(plus["exact"] - minus["exact"]) < 2e-15
                assert bounds[0] < 0 < bounds[1]
            if owner == 1:
                assert (
                    max(
                        abs(
                            m["one_internal_repair"]["unconditional_boundary_pulse"]
                            - members["0"]["one_internal_repair"][
                                "unconditional_boundary_pulse"
                            ]
                        )
                        for m in members.values()
                    )
                    < 2e-15
                )
            families[str(owner) + "_" + family] = dict(
                arms=members,
                entropy_secant=(plus["entropy"] - minus["entropy"]) / span,
                reference_modular_score_secant=sx,
                score_inferred_from_boundary=measured,
                simultaneous_99_corrected=bounds,
                area_secant=kappa * (plus["measured"] - minus["measured"]) / span,
            )
        out[scheme] = dict(
            reference_only_area_per_pulse=kappa,
            reference_only_price_nats_per_area=price
            if scheme == "ordinary_modular"
            else None,
            reference_pulses=zero,
            calibration_domain="port-0 ordinary shell before held draws",
            arms=families,
        )
    data = dict(
        seed=SEED,
        reference_counts=cal.tolist(),
        reference_count_total=NREF,
        per_gateway_trials=N,
        negative_log_frequencies=k.tolist(),
        normalization_z=z,
        reference_score_error=err,
        modular_recipe_probabilities=weights.tolist(),
        experiments=out,
    )
    target = HERE / "weighted-pulses.json"
    if opts.write:
        target.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(target.read_bytes()) == data
    for name, p in out.items():
        print(name, "price", p["reference_only_price_nats_per_area"])
        for k, v in p["arms"].items():
            print(
                k,
                round(v["score_inferred_from_boundary"], 6),
                [round(x, 6) for x in v["simultaneous_99_corrected"]],
            )


if __name__ == "__main__":
    main()
