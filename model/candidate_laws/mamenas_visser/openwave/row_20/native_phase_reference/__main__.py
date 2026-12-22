"""Check the native sign interface and the phase ambiguity at calibrated dwell."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as formation

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..before_sign_current import __main__ as before
from ..delayed_field_apertures import __main__ as delayed
from ..formed_source_work import __main__ as formed
from ..joint_current_aperture import __main__ as joint
from ..ordinary_loop_pickup import __main__ as ordinary
from ..phase_even_work_pickup import __main__ as heat
from ..retained_boundary_delay import __main__ as retained

HERE = Path(__file__).parent
OUT = HERE / "records.json"
STATIONS = (305129, 305137)
STOPS = (1, 3, 4, 7)
SHOTS = 2**19
TOL = 3e-12
AXES = {"X": joint.SWAP, "Y": joint.CURRENT}


def rounded(x):
    return np.round(x, 12).tolist()


def native_interface(topology, archive):
    owners = topology["enrolled_owners"]
    columns = defaultdict(list)
    for a, b, sa, sb, p, q, _ in topology["enrolled_links"]:
        columns[p, q].append((a, sa, b, sb))
    ordinary.passive_components(topology)
    recorded = ordinary.routes.baseline_words(archive, owners)
    stop = max(recorded)
    patch = formation.Slice(
        tuple(int(o["address"]) for o in owners),
        np.zeros(len(owners), dtype=int),
        stop,
        {k: np.array(v, dtype=int).T for k, v in columns.items()},
    )
    actual = formation.evolve(patch, 202, 0, stop, formation.wide_draws(202))
    pinch = formation.evolve(
        patch, 202, 0, stop, formation.wide_draws(202), arm="pinch"
    )
    assert set(actual) == {
        "owners",
        "words",
        "sign_banks",
        "click_words",
        "norm_error",
        "sector_error",
        "minimum_draw_margin",
    }
    assert actual["sign_banks"].dtype == np.uint8
    assert actual["click_words"].dtype == np.uint16
    np.testing.assert_array_equal(actual["words"], [o["sector_word"] for o in owners])
    differs = [0, 0]
    raw = {}
    for n, (signs, clicks) in recorded.items():
        native_signs = actual["sign_banks"][n - 1]
        changed_signs = pinch["sign_banks"][n - 1]
        native_clicks = actual["click_words"][n - 1]
        changed_clicks = pinch["click_words"][n - 1]
        np.testing.assert_array_equal(native_signs[:, :30], signs[:, :30])
        np.testing.assert_array_equal(native_clicks, clicks)
        bits = sum(
            int(x).bit_count()
            for x in (native_signs[:, :30] ^ changed_signs[:, :30]).ravel()
        )
        difference = sum(
            int(x).bit_count() for x in (native_clicks ^ changed_clicks).ravel()
        )
        for a, b, sa, sb, *_ in topology["enrolled_links"]:
            assert (
                native_signs[a, 30 + sa]
                == signs[a, 30 + sa]
                == native_signs[b, 30 + sb]
                == signs[b, 30 + sb]
            )
            bits += int(
                native_signs[a, 30 + sa] ^ changed_signs[a, 30 + sa]
            ).bit_count()
        differs[0] += bits
        differs[1] += difference
        raw[str(n)] = {
            "pinch_comparison_and_terminal_bit_differences": [bits, difference],
            "native_enrolled_words": native_clicks.tolist(),
        }
    assert all(differs)
    return {
        "formation_implementation_sha256": digest(Path(formation.__file__)),
        "ordinary_return_keys": sorted(actual),
        "archived_comparison_bits": len(recorded)
        * 8
        * (30 * len(owners) + len(topology["enrolled_links"])),
        "archived_terminal_bits": len(recorded) * len(owners) * 24,
        "pinch_comparison_and_terminal_differences": differs,
        "dates": raw,
    }


def phase_probability(basis, wave):
    analyzers = [(basis[:, 0] + p * basis[:, 1]) / np.sqrt(2) for p in (1, -1j)]
    return np.array([abs(np.vdot(read, wave)) ** 2 for read in analyzers])


def two_book_returns(basis, turns, reciprocal):
    clock = formed.rotation((1, 8), ordinary.CAL_COUNT, 1)
    resting = (basis[:, 0] + basis[:, 1]) / np.sqrt(2)
    ground = basis[:, 0]
    data = {}
    for n in STOPS:
        moving = np.linalg.matrix_power(clock, n) @ resting
        modes = {
            "left_visits": (moving, resting),
            "right_visits": (resting, moving),
            "equal_visits": (moving, moving),
            "source_removed": (ground, moving),
        }
        arms = {}
        for k, (name, (left, right)) in enumerate(modes.items()):
            p, inbound = ordinary.count_law(left, right)
            np.testing.assert_allclose(
                ordinary.count_law(right, left)[1], inbound, rtol=0, atol=TOL
            )
            quadratures = np.array([phase_probability(basis, r) for r in (left, right)])
            # The chronological return is conditioned on every native count,
            # not just a selected word. Both clocks have independent frames.
            for turn in turns:
                returned = [turn @ endpoint for endpoint in (left, right)]
                np.testing.assert_allclose(
                    ordinary.count_law(*returned)[1], inbound, rtol=0, atol=TOL
                )
                for again in reciprocal:
                    for endpoint, prediction in zip(returned, quadratures, strict=True):
                        replay = turn.conj().T @ again.conj().T @ (again @ endpoint)
                        np.testing.assert_allclose(
                            phase_probability(basis, replay),
                            prediction,
                            rtol=0,
                            atol=TOL,
                        )
            banks = {}
            for s in STATIONS:
                rng = np.random.default_rng([s, n, k, 305139])
                local = rng.binomial(SHOTS, np.clip(quadratures, 0, 1))
                np.testing.assert_array_less(
                    abs(local / SHOTS - quadratures), radius(SHOTS)
                )
                banks[str(s)] = {
                    "local_left_right_X_Y_counts": local.tolist(),
                    "forward_and_reciprocal_count_histogram": counts(
                        rng, np.outer(inbound, inbound), SHOTS
                    ).tolist(),
                }
            arms[name] = {
                "minus_probability": round(p, 12),
                "forward_return_joint_count_law": rounded(np.outer(inbound, inbound)),
                "local_phase_probabilities": rounded(quadratures),
                "independently_drawn_banks": banks,
            }
        assert (
            arms["left_visits"]["forward_return_joint_count_law"]
            == arms["right_visits"]["forward_return_joint_count_law"]
        )
        assert arms["equal_visits"]["minus_probability"] == 0
        assert arms["source_removed"]["minus_probability"] == 0.25
        data[str(n)] = arms
    return data


def hypothetical_pointer(emitter, gamma, n, embeddings):
    wave = np.eye(2)[:, emitter]
    references = {}
    for polarity in (-1, 1):
        changed = before.phase_dilation(wave, np.exp(polarity * 1j * gamma * n))
        for i, preparation in enumerate(before.P):
            np.testing.assert_allclose(
                abs(changed[:, i]) ** 2, abs(preparation @ wave) ** 2, rtol=0, atol=TOL
            )
        meter = {}
        for label, axis in AXES.items():
            aperture = np.zeros((3, 3, 2, 2), dtype=complex)
            committed = np.zeros_like(aperture)
            for k, tag in enumerate(before.SIGNS, 1):
                wave_after = changed @ before.pointer_weights(tag, axis).T
                aperture[k, 0] = wave_after @ wave_after.conj().T
                for j, sign in enumerate(before.P, 1):
                    committed[k, j] = sign @ aperture[k, 0] @ sign
            p = before.observer_law(aperture, embeddings[0])
            for embedding in embeddings[1:]:
                np.testing.assert_allclose(
                    before.observer_law(aperture, embedding), p, rtol=0, atol=TOL
                )
            metrics = before.summaries(p, emitter)
            assert metrics["mean_receiver_gain"] == 0.5
            assert metrics["mean_left_right_and_current"][2] == 0
            fresh = before.summaries(
                before.observer_law(committed, embeddings[0]), emitter
            )
            assert fresh["pointer_current_correlation"] == 0
            meter[label] = {
                "summary": metrics,
                "complete_law": p,
                "fresh_sharp_commit": fresh,
            }
        references[str(polarity)] = meter
    assert (
        references["-1"]["Y"]["summary"]["pointer_current_correlation"]
        == references["1"]["Y"]["summary"]["pointer_current_correlation"]
    )
    assert (
        references["-1"]["X"]["summary"]["pointer_current_correlation"]
        == -references["1"]["X"]["summary"]["pointer_current_correlation"]
    )
    return references


def acquire():
    topology, archive, *_ = ordinary.closed.enroll()
    interface = native_interface(topology, archive)
    endpoints = (ordinary.SOURCE, ordinary.PICKUP)
    refs = [retained.local_clock(o, (1, 8), 305143) for o, _ in endpoints]
    bases = [b for b, _ in refs]
    np.testing.assert_array_equal(*bases)
    by_row = {o["row"]: i for i, o in enumerate(topology["enrolled_owners"])}
    edge, _ = heat.contact(topology, by_row, *endpoints)
    native_turns = [formed.rotation(edge, n, 1) for n in range(9)]
    reciprocal = [formed.rotation(edge[::-1], n, 1) for n in range(9)]
    reserve = {
        "outbound": joint.retained_sharp_all_counts(bases, native_turns),
        "reciprocal": joint.retained_sharp_all_counts(bases, reciprocal),
    }
    returns = two_book_returns(bases[0], native_turns, reciprocal)
    waveform = formed.rotation((1, 8), ordinary.CAL_COUNT, 1)
    wave = bases[0]
    gamma = float(
        np.angle(
            np.vdot(wave[:, 0], waveform @ wave[:, 0])
            / np.vdot(wave[:, 1], waveform @ wave[:, 1])
        )
    )
    embeddings = joint.local_port_embedding(wave, native_turns)
    possible = {
        (i, n): hypothetical_pointer(i, gamma, n, embeddings)
        for i in (0, 1)
        for n in STOPS
    }
    law = {
        str(i): {
            str(n): {
                k: {
                    a: {
                        "open": d["summary"],
                        "fresh_sharp_commit": d["fresh_sharp_commit"],
                    }
                    for a, d in v.items()
                }
                for k, v in possible[i, n].items()
            }
            for n in STOPS
        }
        for i in (0, 1)
    }
    previous = json.loads(delayed.OUT.read_text())
    words = {x["date"]: x["books"] for x in previous["held_dates"]}
    panel = []

    def booked(**info):
        if info["lag"]:
            return
        day = info["start"]
        occupied = [
            abs(b.conj().T @ ordinary.get_stock(topology, info, by_row[row], port, 1))
            ** 2
            for b, (row, port) in zip(bases, endpoints, strict=True)
        ]
        data = {}
        for seed, held in words[day].items():
            word = held["complete_gateway_word"]
            assert len(word) == 64
            stage = {}
            for i in (0, 1):
                for n in STOPS:
                    values = {}
                    for polarity, reference in possible[i, n].items():
                        for k, axis in enumerate(AXES):
                            recipe = reference[axis]["complete_law"]
                            p = np.r_[
                                recipe.ravel() * occupied[i][1], occupied[i][[0, 2]]
                            ]
                            draws = {}
                            for s in STATIONS:
                                rng = np.random.default_rng(
                                    [s, day, int(seed), i, n, int(polarity) + 1, k]
                                )
                                outcomes = counts(rng, p, SHOTS)
                                np.testing.assert_array_less(
                                    abs(outcomes / SHOTS - p), radius(SHOTS)
                                )
                                draws[str(s)] = [
                                    [int(j), int(outcomes[j])]
                                    for j in np.flatnonzero(outcomes)
                                ]
                            values[f"{polarity}/{axis}"] = draws
                    removed = counts(
                        np.random.default_rng([305151, day, int(seed), i, n]),
                        np.eye(74)[72],
                        SHOTS,
                    )
                    np.testing.assert_array_equal(np.flatnonzero(removed), [72])
                    stage[f"{i}/{n}"] = {
                        "ordinary_posted_count": word[n - 1].bit_count(),
                        "paired_hypothetical_pointer_words": values,
                        "source_removed_sparse_counts": [[72, int(removed[72])]],
                    }
            data[seed] = {"complete_fixed_ordinary_word": word, "readings": stage}
        panel.append(
            {
                "date": day,
                "formed_rungs_to_admit_and_refuse": rounded(occupied),
                "books": data,
            }
        )

    ordinary.routes.run(
        tuple(day - 1 for day in sorted(words)),
        topology=topology,
        source=archive,
        record_booking=booked,
    )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "prior_aperture_sha256": digest(before.OUT),
        "prior_whole_ordinary_tape_sha256": digest(delayed.OUT),
        "actual_native_interface": interface,
        "independent_endpoint_clocks": [card for _, card in refs],
        "native_material_phase_and_return": returns,
        "non_native_pointer_conditional_laws": law,
        "native_sharp_reserve_support": reserve,
        "complete_joint_shape": [3, 3, 2, 2, 2],
        "last_bins_ground_then_two_rung_refusal": [72, 73],
        "samples_per_bank": SHOTS,
        "held_dates": panel,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    data = json.dumps(acquire(), allow_nan=False, separators=(",", ":")) + "\n"
    if p.parse_args().write:
        OUT.write_text(data)
    elif OUT.read_text() != data:
        raise SystemExit("The native phase-reference receipt differs from replay")
    print(
        "Verified the literal native comparator interface and both reachable clock quadratures"
    )
