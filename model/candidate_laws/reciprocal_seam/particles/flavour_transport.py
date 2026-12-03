"""Measure delivered single-stock labels and three possible spatial paths on native apertures."""

import argparse
import hashlib
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam_history.inputs import tile_bytes

import numpy as np
from scipy.linalg import block_diag
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ..openwave.row_01.collider_field import fixtures, SOURCE13
from ..openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import port_pulses
from ..openwave.row_26.level13_material_probe import graph, exchange

OUT = Path(__file__).with_name("flavour-transport.json")
SHOTS = 1 << 20
TIMES = (0.5, 2.0, 4.0, 8.0, 16.0)
LABELS = ("colour_0", "colour_1", "colour_2", "weak_upper", "weak_lower")


def numbers(a):
    return np.asarray(a).round(10).tolist()


def check_paths(fixture, rng):
    """Compare one and the same coherent source and partner as more gateways are opened."""
    partner = fixture["partner_index"]
    source_ports = fixture["cells"][0]["mouths"]
    receiver_ports = [12 * partner + s for s in fixture["cells"][partner]["mouths"]]
    other = [s for s in source_ports if s != fixture["source_gateway"]]
    out = []
    for radius in (1, 2, 3):
        adj = graph(fixture, radius)
        n = len(adj)
        v = [0] * n
        v[other[0]], v[other[1]] = 1, -1
        first = None
        for step in range(n):
            witness = [v[i] for i in receiver_ports]
            if any(witness):
                first = {"power": step, "integer_amplitudes": witness}
                break
            # Exact integer multiplication by 2H = 17D - adjacency.
            v = [17 * len(nb) * v[j] - sum(v[k] for k in nb) for j, nb in enumerate(adj)]
        h, _ = exchange(adj, 1)
        eigen, vec = np.linalg.eigh((h + 8 * diags([len(a) for a in adj])).toarray())
        hands = []
        for t in (16, 32, 64, 128, 256, 512, 1024):
            transfer = (vec[receiver_ports] * np.exp(-1j * t * eigen)) @ vec[source_ports].T
            launched = (transfer[:, source_ports.index(other[0])]
                        - transfer[:, source_ports.index(other[1])]) / np.sqrt(2)
            probability = round(float(np.vdot(launched, launched).real), 12)
            ranks = np.linalg.svd(transfer, compute_uv=False)
            if first is None:
                assert probability == 0 and ranks[-1] < 1e-10
            hands.append({"exposure": t, "singular_values": numbers(ranks),
                          "antisymmetric_source_catch_probability": probability,
                          "caught_weak_upper": int(rng.binomial(SHOTS, probability)), "caught_other_label": 0})
        assert (first is None) if radius < 3 else first["power"] == 13
        out.append({"radius": radius, "ports": n, "opposite_source_ports": other,
                    "exact_first_nonzero_integer_moment": first,
                    "integer_moments_checked": n if first is None else first["power"] + 1,
                    "measurements": hands})
    return out


def experiment():
    rng = np.random.default_rng(2026120282)
    frames = [np.array(m.evalf(), float).T for m in oriented_cell_frames()]
    pulses = port_pulses([f / np.linalg.norm(f, axis=1)[:, None] for f in frames])
    path_rng = np.random.default_rng(2026120283)
    panels = []
    neutral_total, control_lower = 0, 0
    for identity, fixture in fixtures():
        adj = graph(fixture, 2)
        source = list(fixture["cells"][0]["mouths"])
        pi = fixture["partner_index"]
        remote = [12 * pi + j for j in fixture["cells"][pi]["mouths"]]
        matched = source.index(fixture["source_gateway"])
        h, _ = exchange(adj, 1)
        h = h + 8 * diags([len(a) for a in adj])
        eigen = np.linalg.eigvalsh(h.toarray())
        # Use the already calibrated native port turn, before propagation, on a fresh arm.
        pulse = block_diag(*pulses[fixture["source_gateway"], 1])
        tag_prob = np.abs(pulse)**2
        samples = []
        for t in TIMES:
            initial = np.eye(len(adj))[:, source]
            moved = expm_multiply(-1j * t * h, initial, traceA=h.diagonal().sum() * -1j*t)
            transmission = moved[remote, :]
            path_prob = abs(transmission)**2
            path_counts = []
            for ps in path_prob.T:
                path_counts.append(rng.multinomial(SHOTS, np.append(ps, max(0, 1 - sum(ps)))).tolist())
            # Each colour/weak label is a separately issued batch at the registered source mouth.
            # Receiver keeps one entry per caught stock with label read, pooling its three mouths.
            catch = float(sum(path_prob[:, matched]))
            label_counts = []
            for instrument in (np.eye(5), tag_prob):
                rows = []
                for origin in range(5):
                    ps = instrument[:, origin] * catch
                    counts = rng.multinomial(SHOTS, np.append(ps, 1 - catch))
                    rows.append(counts.tolist())
                label_counts.append(rows)
            assert sum(label_counts[0][3][:3] + label_counts[0][3][4:5]) == 0
            neutral_total += label_counts[0][3][3]
            control_lower += label_counts[1][3][4]
            sigma = np.linalg.svd(transmission, compute_uv=False)
            samples.append({"exposure": t, "path_prob_receiver_by_source": numbers(path_prob),
                            "path_counts_source_by_receiver_then_miss": path_counts,
                            "path_singular_values": numbers(sigma),
                            "smallest_to_largest_path_singular_ratio": round(float(sigma[-1]/sigma[0]), 10),
                            "idle_counts_source_by_label_then_miss": label_counts[0],
                            "source_pulse_counts_source_by_label_then_miss": label_counts[1]})
        panels.append({**identity, "source_mouths": source, "selected_source_mouth": source[matched],
                       "receiver_station": fixture["cells"][pi]["offset"],
                       "receiver_mouths": [j%12 for j in remote],
                       "spectral_bounds_all_five_labels": numbers(eigen[[0,-1]]),
                       "pulse_label_prob_receiver_by_source": numbers(tag_prob), "measurements": samples,
                       "path_refinement": check_paths(fixture, path_rng)})
    assert neutral_total > 0 and control_lower > 0
    return {"shots_each_batch": SHOTS, "seed": 2026120282, "path_refinement_seed": 2026120283, "labels": LABELS,
            "colour_charge_e": "1/3", "neutral_single_stock_labels": ["weak_upper"],
            "prepared_coloured_and_weak_stocks": True, "vacant_other_ports": True,
            "native_geometry_sha256": [hashlib.sha256(SOURCE13.read_bytes()).hexdigest(), hashlib.sha256(tile_bytes()).hexdigest()],
            "idle_caught_neutral": neutral_total, "idle_converted_neutral": 0,
            "known_source_pulse_caught_lower_from_upper": control_lower, "fixtures": panels}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(experiment(), separators=(",", ":"), allow_nan=False)
    if args.verify:
        if json.loads(result) != json.loads(OUT.read_text()):
            raise ValueError("Changed neutral or colour transport measurements.")
        print("Verified 6 fixtures, 30 flight comparisons, five internal tags, three path channels and native pulse controls.")
    else:
        print(result)
