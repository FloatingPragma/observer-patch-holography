"""Search for linear, electrically driven neutral sidebands on surveyed collider loops."""


import argparse
from hashlib import sha256
import json
from math import asin, log, pi, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[5]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data
import subprocess

import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "openwave/row_19/level13-collider.json"
RECEIPT = HERE / "carrier-sidebands.json"
SHOTS = 1 << 27
TIMES = range(9)
SEED = 20261202163


def measured_rings():
    old = json.loads((archive_data() / "colour-routes.json").read_bytes())["routes"]
    rings = [{**r, "birth_rank": None} for r in old]
    for row in json.loads(SOURCE.read_bytes())["measurements"]:
        fixture = row["fixture"]
        cells = fixture["cells"]
        graph = nx.Graph()
        facing = {}
        for a, p, b, q in fixture["gateways"]:
            graph.add_edge(a, b)
            facing[a, b] = p
            facing[b, a] = q
        partner = fixture["partner_index"]
        graph.remove_edge(0, partner)
        # Choose by native address before launching any excitation.
        options = [
            p for p in nx.all_simple_paths(graph, partner, 0, cutoff=5) if len(p) == 6
        ]
        back = min(options, key=lambda p: [cells[i]["offset"] for i in p])
        loop = [0, *back[:-1]]
        wiring = nx.Graph(fixture["local_edges"])
        for width in (3, 4, 5):
            sites = []
            for j, home in enumerate(loop):
                first = facing[home, loop[j - 1]]
                last = facing[home, loop[(j + 1) % 6]]
                path = min(
                    p
                    for p in nx.all_simple_paths(wiring, first, last, cutoff=width - 1)
                    if len(p) == width
                )
                sites.extend(
                    {"station": cells[home]["offset"], "port": p} for p in path
                )
            # Place the signed source command on the original donor's forming mouth.
            emitter = width - 1
            sites = sites[emitter:] + sites[:emitter]
            assert sites[0]["station"] == row["birth"]["source_offset"]
            assert sites[1]["station"] == row["birth"]["partner_offset"]
            assert sites[0]["port"] == fixture["source_gateway"]
            rings.append(
                {
                    "fixture": row["birth"]["component_id"],
                    "birth_rank": row["birth"]["formation_rank"],
                    "board": "l13",
                    "length": 6 * width,
                    "sites": sites,
                }
            )
    assert len(rings) == 24
    for r in rings:
        sites = r["sites"]
        assert (
            len({(s["station"], s["port"]) for s in sites}) == len(sites) == r["length"]
        )
        assert len({s["station"] for s in sites}) == 6
    return rings


def joint_distribution(parked, driven, axis):
    """Joint Ramsey-sign and port outcome, with disjoint bins for both signs."""
    cross = parked.conj() * driven
    quadrature = cross.real if axis == "X" else cross.imag
    diagonal = (abs(parked) ** 2 + abs(driven) ** 2) / 4
    probabilities = np.r_[diagonal + quadrature / 2, diagonal - quadrature / 2]
    assert np.min(probabilities) > -1e-10 and abs(probabilities.sum() - 1) < 1e-9
    probabilities = np.maximum(0, probabilities)
    return probabilities / probabilities.sum()


def acquire(ring, m, amps, rng, arm_bound):
    n = ring["length"]
    sites = ring["sites"]
    signed_bounds = []
    spectra = []
    digest = sha256()
    sample = {}
    source_detections = {}
    for t in TIMES:
        parked, positive, negative = amps[:, t]
        idle = rng.multinomial(SHOTS, abs(parked) ** 2 / np.sum(abs(parked) ** 2))
        digest.update(idle.astype("<u4").tobytes())
        readings = []
        occupancies = []
        for state in (positive, negative):
            channels = []
            occ = rng.multinomial(SHOTS, abs(state) ** 2 / np.sum(abs(state) ** 2))
            occupancies.append(occ)
            digest.update(occ.astype("<u4").tobytes())
            for axis in ("X", "Y"):
                counts = rng.multinomial(SHOTS, joint_distribution(parked, state, axis))
                digest.update(counts.astype("<u4").tobytes())
                channels.append((counts[:n] - counts[n:]) / SHOTS)
            readings.append(channels[0] + 1j * channels[1])
        # The Fourier score uses measured local pointer signs and named port addresses.
        difference = (readings[0] - readings[1]) / (2j)
        spectrum = n * np.fft.fft(difference)
        spectra.append(spectrum)
        k = 2 * pi * m / n
        expected = np.exp(-1j * (np.cos(k) - np.cos(k + 2 * pi * np.arange(n) / n)) * t)
        radius = 2 * sqrt(2) * n * arm_bound
        assert np.max(abs(spectrum - expected)) <= radius
        actual = (occupancies[0] - occupancies[1]) / SHOTS
        predicted = abs(positive) ** 2 - abs(negative) ** 2
        assert np.max(abs(actual - predicted)) <= 2 * arm_bound
        signed_bounds.append(float(max(abs(actual))))
        if t in (4, 8) and m == n // 4:
            sample[str(t)] = {
                "parked": idle.tolist(),
                "plus": occupancies[0].tolist(),
                "minus": occupancies[1].tolist(),
                "sidebands_q123": [
                    [round(z.real, 6), round(z.imag, 6)] for z in spectrum[1:4]
                ],
            }
        for j in range(1, n // 2 + 1):
            hit = (occupancies[0][j] - idle[j]) / SHOTS
            if abs(hit) > 2 * arm_bound and j not in source_detections:
                source_detections[j] = {
                    "exposure": t,
                    "port_edges": j,
                    "site": sites[j],
                    "positive_minus_parked": round(float(hit), 8),
                }
    y = np.asarray(spectra)[:, 1:4]
    angles = np.unwrap(np.angle(y), axis=0)
    error = asin(radius)
    assert 2 + 2 * error < pi
    freq = -(angles[-1] - angles[0]) / 8
    k = 2 * pi * m / n
    modes = []
    for q, estimate in enumerate(freq, 1):
        expect = np.cos(k) - np.cos(k + 2 * pi * q / n)
        assert abs(estimate - expect) <= 2 * error / 8
        modes.append(
            {
                "q": q,
                "signed_frequency": round(float(estimate), 6),
                "prediction": round(float(expect), 6),
            }
        )
    return {
        "carrier": m,
        "frequency_halfwidth": round(2 * error / 8 + 1e-6, 6),
        "modes": modes,
        "max_abs_signed_density_difference": round(max(signed_bounds), 6),
        "first_positive_vs_parked_detections": list(source_detections.values()),
        "counts_digest": digest.hexdigest(),
        "illustrative_acquisitions": sample,
    }


def empty_carrier_control():
    # In this chamber every port already has one weak-upper stock. Restrict
    # the electromagnetic pulse and each seam to the no-weak-down sector.
    up = np.array([1, 0])
    upper_pair = np.kron(up, up)
    swap = np.eye(4)[[0, 2, 1, 3]]
    electric = np.diag([0, -1])
    assert np.array_equal((np.eye(4) - swap) @ upper_pair, np.zeros(4))
    for sign in (1, -1):
        pulse = np.diag(np.exp(1j * sign * pi / 2 * np.diag(electric)))
        assert np.array_equal(pulse @ up, up)
    return {
        "prepared_upper_charge": 0,
        "observed_down_stocks": 0,
        "local_electric_drive_phase_on_upper": 0,
        "exchange_eigenvalue": 0,
        "induced_charged_click_probability_at_every_port": 0,
        "coherent_sideband_response_at_every_port": 0,
        "method": "Exact upper-sector projection of every electric pulse and swap. Applies at any circuit size and exposure in this apparatus.",
    }


def run():
    issued = subprocess.check_output(
        ["node", HERE / "carrier_sideband_kernel.mjs", (archive_data().parent / "engine/material-wave.wasm")]
    )
    kernels = {}
    verified = 0
    for size, readings in json.loads(issued).items():
        n = int(size)
        raw = np.asarray(readings)
        amps = raw[..., 0] + 1j * raw[..., 1]
        ks = 2 * pi * np.arange(n) / n
        energies = 1 - np.cos(ks)
        for m, k in enumerate(ks):
            incoming = np.exp(1j * k * np.arange(n)) / sqrt(n)
            for i, sign in enumerate((0, 1, -1)):
                launch = incoming.copy()
                launch[0] *= np.exp(1j * sign * pi / 2)
                for t in TIMES:
                    solution = np.fft.ifft(
                        np.exp(-1j * energies * t) * np.fft.fft(launch)
                    )
                    assert np.max(abs(solution - amps[m, i, t])) < 1e-9
                    verified += 1
        if n == 24:
            for m in (6, 18):
                assert (
                    np.max(np.abs(abs(amps[m, 1]) ** 2 - abs(amps[m, 2]) ** 2)) < 1e-9
                )
        kernels[n] = amps
    rings = measured_rings()
    # Simultaneously bound all sampled source/axis/site/Fourier score means. Each
    # per-copy Fourier score is between -1 and +1, irrespective of port count.
    means = sum(r["length"] ** 2 * len(TIMES) * 11 for r in rings)
    arm_bound = sqrt(2 * log(2 * means / 0.01) / SHOTS)
    rng = np.random.default_rng(SEED)
    panels = []
    for r in rings:
        n = r["length"]
        acquired = [acquire(r, m, kernels[n][m], rng, arm_bound) for m in range(n)]
        selected = sorted({0, n // 4, (-(n // 4)) % n})
        panels.append(
            {
                "board": r["board"],
                "fixture": r["fixture"],
                "birth_rank": r["birth_rank"],
                "ports": r["sites"],
                "size": n,
                "all_carriers": n,
                "source_signed_density_bound": round(2 * arm_bound + 1e-7, 7),
                "all_carriers_acquisition_digest": sha256(
                    json.dumps(acquired, sort_keys=True).encode()
                ).hexdigest(),
                "selected_carriers": [acquired[m] for m in selected],
            }
        )
    return {
        "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "routes_sha256": sha256((archive_data() / "colour-routes.json").read_bytes()).hexdigest(),
        "wasm_sha256": sha256((archive_data().parent / "engine/material-wave.wasm").read_bytes()).hexdigest(),
        "seed": SEED,
        "simulated_copies_per_pointer": SHOTS,
        "native_ring_count": len(rings),
        "one_stock_carriers": sum(r["length"] for r in rings),
        "nonzero_carrier_sideband_comparisons": sum(
            r["length"] * (r["length"] - 1) for r in rings
        ),
        "independent_wasm_to_fourier_waveform_comparisons": verified,
        "empty_carrier_control": empty_carrier_control(),
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = run()
    if args.verify:
        if data != json.loads(RECEIPT.read_bytes()):
            raise ValueError("Sideband source or observer counts changed")
        print(
            f"Verified {data['native_ring_count']} native-route acquisitions and {data['nonzero_carrier_sideband_comparisons']} nonzero sideband comparisons."
        )
    else:
        print(json.dumps(data, indent=2))
