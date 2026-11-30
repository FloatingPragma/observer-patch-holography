"""Join the recorded daughter, timed signed flux and same-source energy receipts."""

import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_09.recapture import __main__ as recapture
from ...row_11.large_slice.lepton_search import direct_x_arrival as donor
from ...row_11.large_slice.lepton_search.shared_gauge_link import __main__ as link

HERE = Path(__file__).parent
RECORDS = HERE / "records.json"
SEEDS = (245341, 245357)
STARTS = 2**23
EPS = 2e-10
OUTCOMES = {
    "dressed": (1, "dressed", "own"),
    "ordinary": (1, "ordinary", "own"),
    "bare": (1, "bare", "own"),
    "reversed": (-1, "dressed", "own"),
    "erase_reservoir": (1, "dressed", "erase"),
    "crossed_clock": (1, "dressed", "crossed"),
}


def booked_source():
    frame, clear, turn, note = donor.booking()
    lab = donor.work.lab
    bank = json.loads(lab.RECEIPT.read_bytes())["capture"]
    other = bytes.fromhex(bank["sign1000"])[note["internal_seam"]]
    edge = (note["source"], note["clear_receiver"])
    assert edge == (8, 9)
    return (
        frame[:, 0],
        clear,
        (turn, lab.sim.rotation(*edge, other.bit_count())),
        {
            **note,
            "second_offer_source_sweep": 1000,
            "second_offer_bank_hex": f"{other:02x}",
        },
    )


def crossing_law(mark, clear, turns, direction, family):
    """Keep flux independently in its link register and record every offered sign."""
    mover, host = link.tag(mark, True), link.tag(clear, False)
    left, right = (mover, host) if direction > 0 else (host, mover)
    states = [((), link.ready(left, right), mover)]
    output = defaultdict(float)
    perm = link.dressed_exchange()
    where = 1 if direction > 0 else 0
    left_sector, right_sector, _ = np.indices(link.SHAPE) // 3
    source, destination = (
        (left_sector, right_sector) if where else (right_sector, left_sector)
    )
    for time, turn in enumerate(turns, 1):
        waiting = []
        for trail, wave, reference in states:
            if family == "ordinary":
                branches = [(0, link.local_turn(wave, turn), turn @ reference)]
            else:
                exchange = (
                    link.exchange(wave, perm)
                    if family == "dressed"
                    else wave.swapaxes(0, 1)
                )
                branches = [
                    (1, (wave + exchange) / 2, reference),
                    (
                        -1,
                        link.local_turn((wave - exchange) / 2, turn),
                        turn @ reference,
                    ),
                ]
            for sign, state, transported in branches:
                moved = state * (destination == 1)
                stayed = state * (destination == 0)
                # Read occupation independently on the two regional ports.
                np.testing.assert_allclose(moved * (source != 0), 0, atol=EPS)
                np.testing.assert_allclose(stayed * (source != 1), 0, atol=EPS)
                mass = np.abs(moved) ** 2
                for i, flux in enumerate(link.LEVELS):
                    w = float(mass[:, :, i].sum())
                    if w < EPS:
                        continue
                    arr = moved[:, :, i]
                    read = (
                        arr @ transported.conj() if where else transported.conj() @ arr
                    )
                    np.testing.assert_allclose(
                        np.vdot(read, read).real, w, atol=EPS, rtol=0
                    )
                    assert flux == (direction if family == "dressed" else 0)
                    output[
                        (
                            time,
                            f"{trail + (sign,)}",
                            int(flux),
                            direction,
                            "original_daughter",
                            direction,
                            direction,
                        )
                    ] += w
                if time < len(turns):
                    waiting.append((trail + (sign,), stayed, transported))
                else:
                    stay = float(np.vdot(stayed, stayed).real)
                    if stay > EPS:
                        np.testing.assert_allclose(stayed[:, :, [0, 2]], 0, atol=EPS)
                        output[(0, f"{trail + (sign,)}", 0, 0, "no_arrival", 0, 0)] += (
                            stay
                        )
        states = waiting
    assert abs(sum(output.values()) - 1) < EPS
    arrived = sum(p for (t, *_), p in output.items() if t > 0)
    np.testing.assert_allclose(arrived, 0 if family == "ordinary" else 3 / 4, atol=EPS)
    return output


def neutral_law(service, line, exposure):
    """Use the still enrolled reservoir between the two independent probes."""
    output = defaultdict(float)
    for (a, tag_a, interim), pa in service.outcomes(
        recapture.LOW, line, exposure
    ).items():
        if a == "R":
            output[(a, tag_a, "-", 0, interim)] += pa
            continue
        for (b, tag_b, after), pb in service.outcomes(
            recapture.LOW, interim, exposure
        ).items():
            output[(a, tag_a, b, tag_b, after)] += pa * pb
    return output


def joined(donor_service, receivers, line, transport, exposure, selection):
    record = {}
    for (flag, tag, mode), p in donor_service.outcomes(
        recapture.MIDDLE, 0, exposure
    ).items():
        if flag != "K" or tag != recapture.LOW or mode != line:
            record[
                (flag, tag, mode, 0, "-", 0, 0, "unoffered", "-", 0, "-", 0, mode, 0, 0)
            ] = p
            continue
        others = receivers["crossed" if selection == "crossed" else "own"]
        neutral = neutral_law(others, 0 if selection == "erase" else mode, exposure)
        for c, n in product(transport, neutral):
            record[(flag, tag, mode, *c[:5], *n, *c[5:])] = (
                p * transport[c] * neutral[n]
            )
    bank = {k: v for k, v in record.items() if v > EPS}
    assert abs(sum(bank.values()) - 1) < 20 * EPS
    return bank


def energy_exclusion(chart, menu, line, archive, chart_cal):
    pairs = np.triu_indices(len(menu) - 1)
    sum_exact = menu[1:][pairs[0]] + menu[1:][pairs[1]]
    idx = int(np.argmin(abs(sum_exact - menu[line])))
    data = []
    for station, cal in zip(
        archive["readings"][chart]["stations"], chart_cal, strict=True
    ):
        bound = np.array(
            station["long_neutral_pilot"]["short_and_long_neutral_intervals"]
        )
        assert np.all(bound[:, 0] <= menu[1:]) and np.all(menu[1:] <= bound[:, 1])
        elo, ehi = cal["conserving_donor_interval"]
        lo, hi = (
            bound[pairs[0], 0] + bound[pairs[1], 0],
            bound[pairs[0], 1] + bound[pairs[1], 1],
        )
        sep = np.maximum(elo - hi, lo - ehi)
        margin = float(sep.min())
        assert margin > 0
        data.append(
            {
                "number_of_pairs": len(lo),
                "minimum_gap": margin,
                "emitted_interval": [elo, ehi],
                "closest_held_pair": [int(pairs[i][sep.argmin()]) + 1 for i in (0, 1)],
            }
        )
    return {
        "stations": data,
        "closest_nominal_pair": [int(pairs[i][idx]) + 1 for i in (0, 1)],
        "closest_nominal_pair_energy": round(float(sum_exact[idx]), 12),
    }


def split_control(menu, line, nearest, source_probability, chart):
    first, second = nearest
    emitted = float(menu[line])
    first_energy = float(menu[first])
    original_second = float(menu[second])
    complementary = emitted - first_energy
    exposure = 32
    rng = np.random.default_rng([241102, int(chart[1:])])
    calibration = {}
    for label, energy in {
        "emitted": emitted,
        "first": first_energy,
        "original_second": original_second,
        "complementary_second": complementary,
    }.items():
        phase = exposure * energy
        assert 0 <= phase < np.pi / 2
        analyser = (np.cos(phase), np.sin(phase))
        words = [counts(rng, [(1 + a) / 2, (1 - a) / 2], STARTS) for a in analyser]
        projections = [float((x[0] - x[1]) / STARTS) for x in words]
        measured = np.arctan2(projections[1], projections[0]) / exposure
        uncertainty = 4 * radius(STARTS) / exposure
        interval = [float(measured - uncertainty), float(measured + uncertainty)]
        assert interval[0] <= energy <= interval[1]
        calibration[label] = {
            "quadrature_counts": [x.tolist() for x in words],
            "energy_interval": interval,
        }

    channels = {}
    for name, receiver_energy, on_resonance in (
        ("original_second", original_second, False),
        ("complementary_second", complementary, True),
    ):
        left, right = (
            calibration["first"]["energy_interval"],
            calibration[name]["energy_interval"],
        )
        summed = [left[0] + right[0], left[1] + right[1]]
        signal = calibration["emitted"]["energy_interval"]
        assert (max(summed[0], signal[0]) <= min(summed[1], signal[1])) == on_resonance
        # The two basis vectors are the incoming line and the two heated receivers.
        energies = np.diag([emitted, first_energy + receiver_energy])
        gate = (
            np.array([[1, -1j], [-1j, 1]]) / np.sqrt(2) if on_resonance else np.eye(2)
        )
        np.testing.assert_allclose(gate.conj().T @ gate, np.eye(2), atol=EPS)
        np.testing.assert_allclose(gate @ energies, energies @ gate, atol=EPS)
        transfer = float(abs(gate[1, 0]) ** 2)
        law = [
            1 - source_probability,
            source_probability * (1 - transfer),
            source_probability * transfer,
        ]
        events = counts(rng, law, STARTS)
        np.testing.assert_allclose(events / STARTS, law, atol=radius(STARTS), rtol=0)
        assert (events[2] > 0) == on_resonance
        channels[name] = {
            "receiver_sum_interval": summed,
            "outcome_counts": events.tolist(),
        }
    return {
        "exposure": exposure,
        "calibration": calibration,
        "outcome_order": [
            "source_refusal",
            "admitted_no_pair",
            "both_receivers_heated",
        ],
        "channels": channels,
    }


def read_bank(exact, seed, chart, exp, setting):
    ordered = sorted(exact)
    p = np.array([exact[key] for key in ordered])
    p /= p.sum()
    rng = np.random.default_rng([seed, chart, exp, setting])
    obs = counts(rng, p, STARTS)
    np.testing.assert_allclose(obs / STARTS, p, atol=radius(STARTS), rtol=0)
    joined_ids = [
        i
        for i, k in enumerate(ordered)
        if k[3] > 0 and ((k[8:10] == ("K", 2)) or (k[10:12] == ("K", 2)))
    ]
    rates = sum(p[j] for j in joined_ids)
    hits = sum(int(obs[j]) for j in joined_ids)
    assert abs(hits / STARTS - rates) < radius(STARTS)
    assert not any(k[8:10] == ("K", 2) and k[10:12] == ("K", 2) for k in ordered)
    return {
        "seed": seed,
        "counts": obs.tolist(),
        "daughter_crossing_and_one_heated_receiver": hits,
        "predeclared_joint_rate": round(float(rates), 12),
    }


def acquire():
    archive_path = recapture.source.HERE / "results.json"
    archive = json.loads(archive_path.read_bytes())
    previous = recapture.HERE / "results.json"
    prior = json.loads(previous.read_bytes())
    assert archive["cyclic_sha256"] == digest(recapture.source.PRIOR)
    native = recapture.source.source_words(
        json.loads(recapture.source.PRIOR.read_bytes())
    )
    mark, clear, turns, booking = booked_source()
    transport = {
        (d, f): crossing_law(mark, clear, turns, d, f) for d, f, _ in OUTCOMES.values()
    }
    chart_lines, services, menus = {}, {}, {}
    for chart in recapture.CHARTS:
        menu, _ = recapture.detector.mode_menu(
            native[chart], recapture.source.source.OMEGA, True
        )
        menus[chart] = menu
        own = recapture.Service(native[chart], menu)
        alternate = next(k for k in recapture.CHARTS if k != chart)
        services[chart] = {
            "own": own,
            "crossed": recapture.Service(native[alternate], menu),
        }
        ((low, line),) = own.edges[recapture.MIDDLE, 0]
        assert low == recapture.LOW
        chart_lines[chart] = line
    cal = recapture.calibrations(archive, chart_lines)
    results = {}
    for chart, receivers in services.items():
        line = chart_lines[chart]
        panels = {}
        for exposure in (96, 192, 384):
            for setting, (arm, (direction, family, choice)) in enumerate(
                OUTCOMES.items()
            ):
                exact = joined(
                    receivers["own"],
                    receivers,
                    line,
                    transport[direction, family],
                    exposure,
                    choice,
                )
                if choice == "own" and family != "ordinary":
                    expected = (
                        prior["panels"][f"{chart}/{chart}/{chart}/{exposure}/retained"][
                            "events"
                        ]["first_or_second_up"]["p"]
                        * 3
                        / 4
                    )
                else:
                    expected = 0
                banks = [
                    read_bank(exact, s, int(chart[1:]), exposure, setting)
                    for s in SEEDS
                ]
                np.testing.assert_allclose(
                    [b["predeclared_joint_rate"] for b in banks],
                    expected,
                    atol=EPS,
                    rtol=0,
                )
                panels[f"{exposure}/{arm}"] = {
                    "joint_words": sorted(exact),
                    "probabilities": [round(exact[k], 12) for k in sorted(exact)],
                    "banks": banks,
                }
        dictionary = energy_exclusion(chart, menus[chart], line, archive, cal[chart])
        source_probability = sum(
            p
            for (flag, tag, mode, *_), p in joined(
                receivers["own"], receivers, line, transport[1, "ordinary"], 192, "own"
            ).items()
            if (flag, tag, mode) == ("K", recapture.LOW, line)
        )
        assert source_probability > 0
        results[chart] = {
            "panels": panels,
            "energy_dictionary": dictionary,
            "two_line_sensitivity_control": split_control(
                menus[chart],
                line,
                dictionary["closest_nominal_pair"],
                source_probability,
                chart,
            ),
        }
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "parent_clock_sha256": digest(archive_path),
        "prior_source_and_calorimetry_sha256": digest(previous),
        "archived_transport": booking,
        "starts": STARTS,
        "word_order": [
            "parent_acceptance",
            "daughter_line",
            "emitted_mode",
            "first_crossing_offer",
            "offered_parities",
            "signed_link",
            "oriented_stock_crossing",
            "terminal_tag",
            "receiver1_acceptance",
            "receiver1_line",
            "receiver2_acceptance",
            "receiver2_line",
            "residual_mode",
            "oriented_source_loss",
            "oriented_receiver_gain",
        ],
        "charts": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(acquire(), indent=2, allow_nan=False) + "\n"
    if args.write:
        RECORDS.write_text(payload)
    elif RECORDS.read_text() != payload:
        raise ValueError("The joined decay records differ from replay")
    print("Verified joined daughter, signed link and neutral detector records.")


if __name__ == "__main__":
    main()
