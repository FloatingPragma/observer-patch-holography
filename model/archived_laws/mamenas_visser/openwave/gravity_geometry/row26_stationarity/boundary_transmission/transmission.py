"""All three native SWAP banks and the outside reporters on a closed cell boundary."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import block_diag
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "refined_geometry"))
from first_variation import (  # noqa: E402
    S,
    B,
    STEP,
    admixture,
    material,
    readout_basis,
    scalar_geometry,
    uncertain_entropy,
)
from shell import AXES, NATIVE_EDGES, law  # noqa: E402
from model.experiments.mamenas_visser_formation.reader import read  # noqa: E402

USB = Path(
    os.getenv(
        "MV_ARCHIVE",
        "/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129",
    )
)
N = 2**28
RISK = 0.01 / 8192
SIGNS = list(product((0, 1), repeat=3))  # 1 means minus.
WORDS = list(product((0, 1), repeat=4))
SEED = 261129262


def source(family, t):
    if family == "same_admixture":
        s = S + t
        return material(0, s, admixture(s))
    return block_diag(
        material(0, 1, B + t)[:3, :3] * float(S),
        material(0, 0, B - t / 9)[3:, 3:] * float(1 - S),
    )


def probabilities(rho, tau):
    p = tuple(
        (1 - law.probability(a, b)) / 2 for a, b in ((rho, rho), (tau, tau), (rho, tau))
    )
    raw = np.array(
        [math.prod(q if e else 1 - q for q, e in zip(p, bits)) for bits in SIGNS]
    )
    active = np.array(
        [
            min(2, max(0, (1 - 2 * a) + (1 - 2 * b) - 2 * (1 - 2 * c))) == 2
            for a, b, c in SIGNS
        ]
    )
    g = sum(raw[active])
    np.testing.assert_allclose(g, p[2] * (1 - p[0] * p[1]), rtol=0, atol=1e-15)
    return np.array(p), raw, g


def ball(source_rho):
    stocks = [source_rho] + [material(i, S, B) for i in range(1, 12)]
    collision = {}
    full = {}
    for e in NATIVE_EDGES:
        p, _, g = probabilities(stocks[e[0]], stocks[e[1]])
        collision[e] = 0.5 / p[2]
        full[e] = 0.5 / g
    return dict(
        cross_bank_radar=scalar_geometry(collision).tolist(),
        active_setting_radar=scalar_geometry(full).tolist(),
        source_edge_distances=[collision[(0, 1)], full[(0, 1)]],
    )


def outside(bath, i):
    if bath == "six_uniform":
        return np.eye(6) / 6
    return material(i, S if bath == "ordinary" else 1 - S, B)


def collect_topology():
    cfg = json.loads((USB / "protocol.json").read_bytes())
    manifest = json.loads((USB / "manifest.json").read_bytes())
    arcs = (USB / "L0.gates").read_bytes()
    assert sha256(arcs).hexdigest() == manifest["files"]["L0.gates"]["sha256"]
    assert (
        sha256(Path(law.__file__).read_bytes()).hexdigest() == cfg["candidate_sha256"]
    )
    cell = next(
        i
        for i, row in enumerate(np.frombuffer(arcs, dtype=np.uint8).reshape(-1, 3))
        if 0 in row % 16
    )
    links = read(USB, 0, cell)["external"]
    for e in links:
        back = read(USB, 0, e["peer_cell"])["external"][e["peer_slot"]]
        assert (back["peer_cell"], back["port"], back["peer_port"]) == (
            cell,
            e["peer_port"],
            e["port"],
        )
    return cell, links, cfg["candidate_sha256"], sha256(arcs).hexdigest()


def interval(k, n):
    return [
        beta.ppf(RISK / 2, k, n - k + 1) if k else 0.0,
        beta.ppf(1 - RISK / 2, k + 1, n - k) if k < n else 1.0,
    ]


def nat_matrix(cell, e):
    p, q = e["port"], e["peer_port"]
    if cell > e["peer_cell"]:
        p, q = q, p
    gen = law.generators(*law.port_vectors())
    mat = law.seam_unitary(law.seam_terms(gen[p], gen[q]), math.sqrt(2))
    return law.kraus(mat)


def joint(distributions):
    out = np.array([1.0])
    for item in distributions:
        out = np.kron(out, item)
    return out


def probabilities_after_word(stock, exterior, bank_rates, g, active, frame):
    base, _, _ = probabilities(stock, exterior)
    probes = readout_basis(AXES[frame])
    terminal = []
    for w in WORDS:
        a, b = stock.copy(), exterior.copy()
        readers = []
        for i, bit in enumerate(w):
            ops = active if bit else law.SECTORS
            a, b = law.channel(ops, a), law.channel(ops, b)
            np.testing.assert_allclose(probabilities(a, b)[0], base, atol=1e-14, rtol=0)
            if i in (0, 3):
                readers.append([law.probability(b, m) for m in probes])
        weight = g ** sum(w) * (1 - g) ** (4 - sum(w))
        terminal.append(weight * np.outer(*readers))
    assert abs(np.sum(terminal) - 1) < 1e-13
    return np.array(terminal)


def execute(rng, cell, links, bath, family, t, arrays):
    own = source(family, t)
    gates = []
    triples = []
    words = []
    for e in links:
        p, q = e["port"], e["peer_port"]
        stock = own if p == 0 else material(p, S, B)
        ext = outside(bath, q)
        bank, raw, g = probabilities(stock, ext)
        tensors = probabilities_after_word(stock, ext, bank, g, nat_matrix(cell, e), q)
        pinched = [
            law.probability(law.channel(law.SECTORS, ext), m)
            for m in readout_basis(AXES[q])
        ]
        if bath != "six_uniform":
            assert np.max(abs(tensors[-1].sum(axis=0) / g**4 - pinched)) > 1e-5
        counts = rng.multinomial(N, (tensors / tensors.sum()).ravel()).reshape(
            tensors.shape
        )
        gates.append(
            dict(
                port=p,
                peer_port=q,
                peer_cell=e["peer_cell"],
                bank_minus=bank.tolist(),
                raw=raw.tolist(),
                activation=g,
                conditional_outside_clicks=tensors.tolist(),
                pinched_exterior_spectrum=pinched,
            )
        )
        key = bath + "_" + family + "_" + str(t).replace("/", "d")
        arrays[key + "_outside_" + str(p)] = counts
        triples.append(raw)
        words.append(tensors.sum(axis=(1, 2)))
    jraw = joint(triples)
    jw = joint(words)
    craw = rng.multinomial(N, jraw / jraw.sum())
    cw = rng.multinomial(N, jw / jw.sum())
    arrays[key + "_one_service_raw"] = craw
    arrays[key + "_all_activations"] = cw
    raw_tensor = craw.reshape(8, 8, 8)
    for i, gate in enumerate(gates):
        observed = raw_tensor.sum(axis=tuple(j for j in range(3) if j != i))
        negative = [
            sum(int(num) for bits, num in zip(SIGNS, observed) if bits[j])
            for j in range(3)
        ]
        acts = sum(
            int(num) for (a, b, c), num in zip(SIGNS, observed) if c and not (a and b)
        )
        gate.update(
            marginal_counts=observed.tolist(),
            three_negative_counts=negative,
            heard_activation=acts,
            activation_interval=interval(acts, N),
        )
        assert (
            gate["activation_interval"][0]
            <= gate["activation"]
            <= gate["activation_interval"][1]
        )
    freq = sum(y["activation"] for y in gates)
    count = sum(y["heard_activation"] for y in gates) / N
    band = np.sum([v["activation_interval"] for v in gates], axis=0)
    return (
        dict(
            gateways=gates,
            mean_transmitted_per_three_services=freq,
            counted_transmitted_per_three_services=count,
            transmitted_interval=band.tolist(),
            complete_joint_raw_checksum=sha256(craw.tobytes()).hexdigest(),
            complete_joint_activation_checksum=sha256(cw.tobytes()).hexdigest(),
        ),
        jraw,
        jw,
    )


def tangent(family):
    if family == "same_admixture":
        # Sector transfers one quarter derivative and common b' = 31/15.
        return math.log(3) + (62 / 45) * math.log(10)
    return math.log(10) / 9


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    opts = p.parse_args()
    rng = np.random.default_rng(SEED)
    cell, edges, digest, arc_sha = collect_topology()
    arrays = {}
    baths = {}
    matter = {}
    for family in ("same_admixture", "opposite_admixtures"):
        members = {}
        for t in (-STEP, 0, STEP):
            rho = source(family, t)
            v = np.array([law.probability(rho, op) for op in readout_basis(AXES[0])])
            counts = rng.multinomial(N, v / v.sum())
            h, hband = uncertain_entropy(counts)
            members[str(t)] = dict(
                six_counts=counts.tolist(),
                measured_entropy=h,
                measured_entropy_bounds=hband,
                spectrum=v.tolist(),
                entropy=-v @ np.log(v),
                geometry=ball(rho),
            )
        pplus, pminus = members[str(STEP)], members[str(-STEP)]
        value = (pplus["measured_entropy"] - pminus["measured_entropy"]) / (
            2 * float(STEP)
        )
        band = [
            (
                pplus["measured_entropy_bounds"][k]
                - pminus["measured_entropy_bounds"][1 - k]
            )
            / (2 * float(STEP))
            for k in (0, 1)
        ]
        assert band[0] > 0
        matter[family] = dict(
            arms=members,
            exact_entropy_derivative=tangent(family),
            held_entropy_secant=value,
            held_entropy_secant_bounds=band,
        )
    for bath in ("ordinary", "six_uniform", "reversed_sectors"):
        families = {}
        for family in matter:
            members = {}
            distributions = {}
            for t in (-STEP, 0, STEP):
                row, raw, w = execute(rng, cell, edges, bath, family, t, arrays)
                members[str(t)] = row
                distributions[str(t)] = (raw, w)
            plus, minus = members[str(STEP)], members[str(-STEP)]
            flux0 = members["0"]["mean_transmitted_per_three_services"]
            geom0 = matter[family]["arms"]["0"]["geometry"]["cross_bank_radar"][0]
            # Absolute area scale uses reference geometry and flux only.
            scale = geom0 / flux0
            measured_scale = (
                geom0 / members["0"]["counted_transmitted_per_three_services"]
            )
            scale_bounds = [
                geom0 / x for x in reversed(members["0"]["transmitted_interval"])
            ]
            span = 2 * float(STEP)
            inc = (
                plus["counted_transmitted_per_three_services"]
                - minus["counted_transmitted_per_three_services"]
            ) / span
            exact = (
                plus["mean_transmitted_per_three_services"]
                - minus["mean_transmitted_per_three_services"]
            ) / span
            bounds = [
                (plus["transmitted_interval"][k] - minus["transmitted_interval"][1 - k])
                / span
                for k in (0, 1)
            ]
            area_bounds = [s * v for s in scale_bounds for v in bounds]
            h = Q(1, 10**6)

            def flux(t):
                return sum(
                    probabilities(
                        source(family, t)
                        if e["port"] == 0
                        else material(e["port"], S, B),
                        outside(bath, e["peer_port"]),
                    )[2]
                    for e in edges
                )

            derivative = (flux(h) - flux(-h)) / (2 * float(h))
            dists = [
                0.5 * np.abs(a - b).sum()
                for a, b in zip(distributions[str(STEP)], distributions[str(-STEP)])
            ]
            terminal_dist = [
                0.5
                * np.abs(
                    np.array(a["conditional_outside_clicks"])
                    - np.array(b["conditional_outside_clicks"])
                ).sum()
                for a, b in zip(plus["gateways"], minus["gateways"])
            ]
            if family == "opposite_admixtures" and bath != "reversed_sectors":
                assert max(dists + terminal_dist) < 8e-15
                assert abs(derivative) < 1e-9
            families[family] = dict(
                arms=members,
                reference_only_area_scale=scale,
                reference_measured_scale=measured_scale,
                reference_only_scale_count_bounds=scale_bounds,
                raw_across_three_and_four_visits_activation_total_variation=dists,
                exterior_reporter_joint_word_total_variations=terminal_dist,
                native_transmission_derivative=derivative,
                reference_normalized_area_derivative=scale * derivative,
                exact_area_secant=scale * exact,
                observed_area_secant=measured_scale * inc,
                simultaneous_area_secant_bounds=[min(area_bounds), max(area_bounds)],
            )
        baths[bath] = families
    data = dict(
        seed=SEED,
        shots_per_panel=N,
        clock_volume_standard="AB cross-sign two-mark radar on all 30 links",
        topology_level=0,
        cell=cell,
        gateway_source_eligible_first=True,
        candidate_sha256=digest,
        gates_sha256=arc_sha,
        raw_sign_order=["inside AA", "outside BB", "cross AB"],
        service_rule="AB minus and at least one self-SWAP plus",
        spectra=matter,
        baths=baths,
    )
    target = HERE / "transmissions.json"
    extras = HERE / "complete-joints.npz"
    if opts.write:
        target.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        np.savez_compressed(extras, **arrays)
    else:
        assert json.loads(target.read_bytes()) == data
        with np.load(extras) as saved:
            assert set(saved.files) == set(arrays)
            for key, raw in arrays.items():
                np.testing.assert_array_equal(raw, saved[key])
    for bath, rr in baths.items():
        print(
            bath,
            [
                (
                    k,
                    round(v["native_transmission_derivative"], 8),
                    round(v["reference_normalized_area_derivative"], 8),
                    [round(z, 5) for z in v["simultaneous_area_secant_bounds"]],
                )
                for k, v in rr.items()
            ],
        )
    print(
        "Matter",
        [
            (k, v["held_entropy_secant"], v["held_entropy_secant_bounds"])
            for k, v in matter.items()
        ],
    )


if __name__ == "__main__":
    main()
