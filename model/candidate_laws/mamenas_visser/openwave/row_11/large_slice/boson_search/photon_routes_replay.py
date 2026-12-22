"""Follow a native contrast change to shared-sign readers beyond a material pair."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ....row_22.lean_10m_evidence.colour_identity_readout import rotation_bank
from ....row_29.emitted_plane.measure import chord_in_receiver_frame

HERE = Path(__file__).resolve().parent
CENSUS = HERE / "photon_routes_census.json"
SOURCE = HERE / "photon_routes_records.json"
RESULT = HERE / "photon_routes_response.json"
IMPULSES = tuple(range(500, 981, 30))
LAGS = 20


def baseline_words(records, owners):
    raw = {}
    for name, item in records["ranges"].items():
        b = bytes.fromhex(item["hex"])
        assert sha256(b).hexdigest() == item["sha256"] and len(b) == item["size"]
        raw[name] = b
    dates = sorted({int(s.split("-")[2]) for s in raw if s.startswith("signs-")})
    bank = {t: [] for t in dates}
    clicks = {t: [] for t in dates}
    for o in owners:
        row = o["row"]
        (band,) = [lo for lo, hi in records["bands"] if lo <= row <= hi]
        off = row - band
        assert int(o["address"]) == int.from_bytes(
            raw[f"owners-{band}"][52 * off : 52 * (off + 1)], "big"
        )
        assert o["sector_word"] == int(np.frombuffer(raw[f"words-{band}"], "<u2")[off])
        for t in dates:
            bank[t].append(
                np.frombuffer(raw[f"signs-{band}-{t}"], "u1").reshape(-1, 33)[off]
            )
            clicks[t].append(
                np.frombuffer(raw[f"clicks-{band}-{t}"], "<u2").reshape(-1, 2)[off]
            )
    return {t: (np.asarray(bank[t]), np.asarray(clicks[t])) for t in dates}


def run(impulses=IMPULSES, *, record_booking=None, topology=None, source=None):
    census_bytes = (
        CENSUS.read_bytes() if topology is None else json.dumps(topology, sort_keys=True).encode()
    )
    source_bytes = (
        SOURCE.read_bytes() if source is None else json.dumps(source, sort_keys=True).encode()
    )
    topology = json.loads(census_bytes)
    owners = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    archive = baseline_words(json.loads(source_bytes), owners)
    addresses = tuple(int(o["address"]) for o in owners)
    words = np.asarray([o["sector_word"] for o in owners])
    rows = [o["row"] for o in owners]
    np.testing.assert_array_equal(sim.source_words(202, addresses, "native"), words)
    tags = (words[:, None] >> np.arange(12)) & 1
    donor = next(i for i, o in enumerate(owners) if o["role"] == "donor")
    peer = next(i for i, o in enumerate(owners) if o["role"] == "receiver")
    live = next(i for i, e in enumerate(links) if {donor, peer} == set(e[:2]))
    donor_port, peer_port = links[live][4:6]
    exits = [i for i, e in enumerate(links) if len({donor, peer} & set(e[:2])) == 1]
    tracked = [live, *exits]
    remote = [i for i in range(len(rows)) if i not in (donor, peer)]
    assert len(exits) == 4
    inside = np.array([rotation_bank(*e) for e in law.LABELLING])
    gateways = np.array([rotation_bank(e[4], e[5]) for e in links])
    for i, e in enumerate(links):
        if not e[-1]:
            np.testing.assert_allclose(
                gateways[i], np.broadcast_to(np.eye(3), gateways[i].shape), atol=1e-13
            )
    for _, _, p, q in topology["exterior_identity_gateways"]:
        g = rotation_bank(p, q)
        np.testing.assert_allclose(g, np.broadcast_to(np.eye(3), g.shape), atol=1e-13)
    clock_ports = [o["internal_clock_port"] for o in owners]
    clock_sites = [np.flatnonzero(np.isin(clock_ports, e)) for e in law.LABELLING]
    n = np.arange(5) / 2
    increments = np.sqrt(n * (4 + n) / 12)
    parked = max(i for i, e in enumerate(law.LABELLING) if donor_port in e)
    draw = sim.wide_draws(202)
    rays = np.zeros((len(rows), 12, 3))
    rays[:, :, 0] = 1
    baseline_clock = np.zeros(len(rows))

    def step(
        ray,
        t,
        interrupt,
        local_u,
        edge_u,
        terminal_u,
        *,
        block_receiver=False,
        source_turn=None,
    ):
        internal_masks = np.empty((len(rows), 30), dtype=np.uint8)
        ticks = np.zeros(len(rows))
        for j in range(30) if t % 2 == 0 else reversed(range(30)):
            a, b = law.LABELLING[j]
            overlap = np.einsum("ij,ij->i", ray[:, a], ray[:, b]) * (
                tags[:, a] == tags[:, b]
            )
            bits = local_u[j] < np.clip((1 - overlap**2) / 2, 0, 1)[:, None]
            counts = bits.sum(axis=1)
            internal_masks[:, j] = np.packbits(bits, axis=1, bitorder="little").ravel()
            ix = clock_sites[j]
            ticks[ix] += increments[np.minimum(counts[ix], 4)]
            for port in (a, b):
                prev = ray[:, port].copy()
                ray[:, port] = (inside[j, counts, tags[:, port]] @ prev[:, :, None])[
                    :, :, 0
                ]
                if j == parked and port == donor_port:
                    if source_turn is not None:
                        source_turn.append(
                            (prev[donor], ray[donor, port].copy(), int(counts[donor]))
                        )
                    if interrupt:
                        ray[donor, port] = prev[donor]
        signs = []
        chances = []
        for i, (a, b, ls, rs, p, q, active) in enumerate(links):
            s = float(ray[a, p] @ ray[b, q]) if tags[a, p] == tags[b, q] else 0.0
            chance = float(np.clip((1 - s * s) / 2, 0, 1))
            bits = edge_u[i] < chance
            signs.append(np.packbits(bits, bitorder="little")[0])
            chances.append(chance)
            if active:
                count = int(bits.sum())
                for owner, port in ((a, p), (b, q)):
                    if block_receiver and i == live and owner == peer:
                        continue
                    ray[owner, port] = (
                        gateways[i, count, tags[owner, port]] @ ray[owner, port]
                    )
        intensity = 1 - ray[:, :, 0] ** 2
        return (
            internal_masks,
            np.array(signs),
            np.array(chances),
            intensity,
            terminal_u < intensity[:, None, :],
            ticks,
        )

    traces = []
    trials = []
    for t in range(1000):
        local_u = [draw(t, sim.INTERNAL, j, addresses, 8) for j in range(30)]
        edge_u = [draw(t, sim.EXTERNAL, e[2], (addresses[e[0]],), 8)[0] for e in links]
        terminal_u = draw(t, sim.READER, 0, addresses, 24).reshape(len(rows), 2, 12)
        if t in impulses:
            perturb = rays.copy()
            if record_booking is not None:
                disconnected = rays.copy()
                disconnected_perturb = rays.copy()
            first = t
            origin = baseline_clock.copy()
            traces = []
        source_turn = [] if record_booking is not None and t in impulses else None
        masks, signs, chances, intensity, clicks, ticks = step(
            rays, t, False, local_u, edge_u, terminal_u, source_turn=source_turn
        )
        baseline_clock += ticks
        if t + 1 in archive:
            bank, term = archive[t + 1]
            np.testing.assert_array_equal(masks, bank[:, :30])
            np.testing.assert_array_equal(clicks @ (1 << np.arange(12)), term)
            for i, (a, b, ls, rs, *_) in enumerate(links):
                assert bank[a, 30 + ls] == signs[i] == bank[b, 30 + rs]
        if t >= impulses[0] and t - first < LAGS:
            _, changed, alt_p, alt_i, alt_clicks, _ = step(
                perturb, t, t == first, local_u, edge_u, terminal_u
            )
            np.testing.assert_array_equal(alt_i[remote], intensity[remote])
            np.testing.assert_array_equal(alt_clicks[remote], clicks[remote])
            other = [i for i in range(len(links)) if i not in tracked]
            np.testing.assert_array_equal(alt_p[other], chances[other])
            if record_booking is not None:
                _, cut, cut_chances, *_ = step(
                    disconnected,
                    t,
                    False,
                    local_u,
                    edge_u,
                    terminal_u,
                    block_receiver=True,
                )
                _, cut_parked, cut_parked_chances, *_ = step(
                    disconnected_perturb,
                    t,
                    t == first,
                    local_u,
                    edge_u,
                    terminal_u,
                    block_receiver=True,
                )
                record_booking(
                    start=first + 1,
                    lag=t - first,
                    source_turn=source_turn,
                    native=signs,
                    parked=changed,
                    disconnected=cut,
                    disconnected_parked=cut_parked,
                    probabilities=chances,
                    parked_probabilities=alt_p,
                    disconnected_probabilities=cut_chances,
                    disconnected_parked_probabilities=cut_parked_chances,
                    clocks=baseline_clock - origin,
                    native_material=rays,
                    parked_material=perturb,
                )
            delta = alt_p[tracked] - chances[tracked]
            traces.append(
                {
                    "lag": t - first,
                    "changed_sign_bits_by_link": [
                        int(x).bit_count() for x in (changed ^ signs)[tracked]
                    ],
                    "minus_probability_change_by_link": np.round(delta, 9).tolist(),
                    "receiver_terminal_max_change": round(
                        float(abs(alt_i[peer] - intensity[peer]).max()), 9
                    ),
                    "receiver_terminal_bits_changed": int(
                        (alt_clicks[peer] != clicks[peer]).sum()
                    ),
                    "native_clock_visits_since_preceding_terminal": np.round(
                        baseline_clock - origin, 8
                    ).tolist(),
                }
            )
            if t - first == LAGS - 1:
                trials.append({"parked_sweep": first + 1, "lags": traces})
    descriptions = []
    summaries = []
    for order, i in enumerate(tracked):
        a, b, ls, rs, p, q, active = links[i]
        outside = next((ix for ix in (a, b) if ix not in (donor, peer)), None)
        reader = peer if active else outside
        baseline = 1 if active or donor in (a, b) else 2
        clockless = []
        first_bits = []
        visits = []
        max_held = 0
        max_effect = 0
        for trial in trials:
            valid = [
                e
                for e in trial["lags"]
                if abs(e["minus_probability_change_by_link"][order]) > 1e-8
            ]
            bits = [
                e for e in trial["lags"] if e["changed_sign_bits_by_link"][order] > 0
            ]
            clockless.append(valid[0]["lag"] if valid else None)
            first_bits.append(bits[0]["lag"] if bits else None)
            if valid:
                visits.append(
                    valid[0]["native_clock_visits_since_preceding_terminal"][reader]
                )
            for event in trial["lags"]:
                val = abs(event["minus_probability_change_by_link"][order])
                max_effect = max(max_effect, val)
                if 0 < event["lag"] < LAGS - 1 and trial["parked_sweep"] == 501:
                    max_held = max(max_held, val)
        chord = chord_in_receiver_frame(addresses[donor], addresses[reader])[:3]
        descriptions.append(
            {
                "rows_ports": [[rows[a], p], [rows[b], q]],
                "reader": rows[reader],
                "donor_to_reader_hops": baseline,
                "geometric_chord_in_reader_chart": np.round(chord, 10).tolist(),
            }
        )
        summaries.append(
            {
                "first_conditional_response_lags": clockless,
                "first_changed_sign_lags": first_bits,
                "first_arrival_receiver_clock_visit_range": [min(visits), max(visits)]
                if visits
                else [],
                "trials_with_resolved_sign_probability": sum(
                    i is not None for i in clockless
                ),
                "trials_with_different_comparison_bit": sum(
                    i is not None for i in first_bits
                ),
                "maximum_abs_conditional_probability_difference": max_effect,
                "first_impulse_maximum_interior_lag_probability_change": max_held,
            }
        )
    # The field is each observer's mean of the three posted external minus-sign
    # probabilities. Each leaf has one nonzero incident difference. Its exclusive
    # outside neighbor sees zero locally and just that leaf amongst its neighbors.
    witness_rows = dict(topology["leaf_and_exclusive_exterior_witness_rows"])
    exterior_bounds = []
    for j, (desc, s) in enumerate(zip(descriptions, summaries, strict=True)):
        if desc["reader"] not in witness_rows:
            continue
        peaks = [
            max(
                abs(e["minus_probability_change_by_link"][j]) / 9
                for e in trial["lags"][1:-1]
            )
            for trial in trials
        ]
        exterior_bounds.append(
            {
                "reader": desc["reader"],
                "witness": witness_rows[desc["reader"]],
                "maximum_abs_normalized_spatial_laplacian_first_impulse": round(
                    peaks[0], 9
                ),
                "first_eight_resolved_interior_residuals": sum(
                    v > 1e-8 for v in peaks[:8]
                ),
                "held_nine_resolved_interior_residuals": sum(
                    v > 1e-8 for v in peaks[8:]
                ),
                "held_nine_range_of_peak_absolute_laplacian": np.round(
                    [min(peaks[8:]), max(peaks[8:])], 9
                ).tolist(),
            }
        )
    return {
        "census_sha256": sha256(census_bytes).hexdigest(),
        "fetched_records_sha256": sha256(source_bytes).hexdigest(),
        "baseline_archive_sweeps": sorted(archive),
        "original_distinct_comparison_bits_checked": len(archive)
        * (len(rows) * 30 + len(links))
        * 8,
        "original_terminal_bits_checked": len(archive) * len(rows) * 24,
        "trial_count": len(trials),
        "dates_per_trial": LAGS,
        "roots_and_clock_rows_in_order": rows,
        "parked_source": rows[donor],
        "active_source_port": donor_port,
        "parked_internal_seam": list(law.LABELLING[parked]),
        "registered_receiving_links": descriptions,
        "response_by_link": summaries,
        "exterior_terminal_bit_and_probability_changes": 0,
        "exclusive_wave_witnesses": exterior_bounds,
        "paired_controls": trials,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    d = run()
    if args.write:
        RESULT.write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")
    elif json.loads(RESULT.read_text()) != d:
        raise SystemExit("Route response replay mismatch")
    print(
        [
            (
                x["reader"],
                x["donor_to_reader_hops"],
                s["trials_with_resolved_sign_probability"],
                s["trials_with_different_comparison_bit"],
            )
            for x, s in zip(d["registered_receiving_links"], d["response_by_link"])
        ]
    )
