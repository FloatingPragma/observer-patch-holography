"""Compare elapsed observer readings over the same-tag staged electric routes."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import groupby
import json
from math import log, pi, sqrt

import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.replay import WEAK_DOWN
from ...row_03.local_clock_fringe.attachments import GAPS, hand_chip
from ...row_03.local_clock_fringe.measure import GAIN
from .carried_route_clock import carried_comparison
from .staged_echo import CALENDAR, CAMERAS, HERE, RECEIVER, RIM, SOURCE, form, stage_rim, staged_columns


OWNERS = [SOURCE, *RIM]
PULSE = pi / 6
SHOTS = 1 << 20
SEED = 2026120367
MAX_INTERVAL = 40
MAX_BANKS = 20000
CLICK_ERROR = sqrt(log(2 * MAX_BANKS / .01) / (2 * SHOTS))
TURN = np.exp(1j * PULSE * np.outer(np.arange(MAX_INTERVAL + 1), GAPS))
RECEIPT = HERE / "observer-route-clocks.json"


def charged_events(stage, dwell):
    """Date the interval at its initial custodian and identify the next by sharp charge."""
    history = []
    owner = RECEIVER if stage[3] == WEAK_DOWN else SOURCE

    def read(kind, contact, stocks, field):
        nonlocal owner
        arrived, = (site for site in OWNERS if stocks[site] == WEAK_DOWN)
        assert field.enclosed([arrived]) == -3
        if owner != arrived:
            assert kind == "exchange" and (owner, arrived) == contact
        history.append((kind, contact, owner, arrived))
        owner = arrived

    arms = stage_rim(*form(0), stage, dwell, CALENDAR, timing_reader=read)
    assert arms["chargedAperture"] == owner and arms["rimAndMagneticThirds"] == ["0"] * 7
    return history


@cache
def chip_response(exposure_pulses):
    generator, preparations = hand_chip()
    propagator = expm(-1j * exposure_pulses * PULSE * generator)
    return np.concatenate([abs((propagator @ prep)[0]) ** 2 for prep in preparations])


def elapsed(first, last):
    """Invert only the two local click records on the declared integer pulse window."""
    def quadratures(counts):
        word = (np.asarray(counts).reshape(2, 2) / SHOTS - 1 / 6) / GAIN
        return word[:, 0] + 1j * word[:, 1]

    residual = np.abs(quadratures(last) - TURN * quadratures(first))
    radius = 2 * sqrt(2) * CLICK_ERROR / GAIN
    possible = np.flatnonzero((residual <= radius).all(axis=1))
    if len(possible) != 1:
        raise ValueError(f"Clock interval has {len(possible)} admissible readings")
    return int(possible[0])


class StationBank:
    """Fresh local port-zero counts. Each stamp has slow/fast, cosine/sine banks."""

    def __init__(self):
        self.rng = np.random.default_rng(SEED)
        self.banks = 0
        # Distinct initial displays. The receiver runs at twice the source's
        # pulse density; its rate must be read on the calibration copies.
        self.origins = {owner: (i + 1) / 3 for i, owner in enumerate(OWNERS)}
        self.drive = {owner: 2 if owner == RECEIVER else 1 for owner in OWNERS}

    def read(self, owner, local_pulses):
        self.banks += 4
        return self.rng.binomial(SHOTS, chip_response(self.origins[owner] + local_pulses)).tolist()

    def calibrate(self):
        stamps = {owner: [self.read(owner, mark * self.drive[owner]) for mark in (0, 1, 3)]
                  for owner in OWNERS}
        ref_first, ref_second, ref_third = stamps[SOURCE]
        ref_unit = elapsed(ref_first, ref_second)
        ref_check = elapsed(ref_first, ref_third)
        rates = {}
        for owner, (first, second, third) in stamps.items():
            rate = Fraction(elapsed(first, second), ref_unit)
            if rate * ref_check != elapsed(first, third):
                raise ValueError(f"Clock {owner} failed its reserved reference comparison")
            rates[owner] = rate
        return stamps, rates


def read_timing_copy(bank, rates, events, control):
    # Labels identify shared bookings. Readout storage uses an ordinal for
    # each label; the reducer infers elapsed values exclusively from clicks.
    required = defaultdict(set)
    periods = []
    for owner, consecutive in groupby(enumerate(events), key=lambda item: item[1][2]):
        interval = list(consecutive)
        begin, end = interval[0][0], interval[-1][0] + 1
        required[begin].add(owner)
        required[end].add(owner)
        periods.append((owner, begin, end))

    ticks = dict.fromkeys(OWNERS, 0)
    readings = defaultdict(dict)

    def stamp(label):
        for site in sorted(required[label]):
            readings[site][label] = bank.read(site, ticks[site])

    stamp(0)
    first_face = next(i for i, event in enumerate(events, 1) if event[0] == "face")
    for label in range(1, len(events) + 1):
        for site in OWNERS:
            ticks[site] += bank.drive[site]
        # Same station intervention in both sharp arms. The negative control
        # gives the extra pulse to a different, out-of-custody station.
        if control is not None and label == first_face:
            ticks[control] += bank.drive[control]
        stamp(label)

    totals = dict.fromkeys(OWNERS, Fraction(0))
    for site, begin, end in periods:
        totals[site] += elapsed(readings[site][begin], readings[site][end]) / rates[site]
    assert all(total.denominator == 1 for total in totals.values())
    return {
        "custody_intervals_owner_first_last": periods,
        "station_click_stamps": dict(readings),
        "elapsed_by_owner": {owner: int(total) for owner, total in totals.items()},
        "total_source_clock_pulses": int(sum(totals.values())),
    }


def study():
    from .route_field_clocks import field_clock_comparison

    camera = (CAMERAS / "face.json").read_bytes()
    manifest = json.loads((HERE / "staged-echo.json").read_bytes())
    digest = sha256(camera).hexdigest()
    assert digest == "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
    packet = json.loads(camera)
    assert (packet["run"], packet["release"]) == (manifest["run"], manifest["release"])
    assert manifest["manifestSha"] == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    bank = StationBank()
    shared, rates = bank.calibrate()
    stages = list(staged_columns())
    panels = []
    for dwell, control in ((0, None), (5, None), (10, None), (0, RIM[3]), (0, RIM[4])):
        moving, parked = (charged_events(stage, dwell) for stage in stages)
        assert [row[:2] for row in moving] == [row[:2] for row in parked]
        arms = [read_timing_copy(bank, rates, events, control) for events in (moving, parked)]
        # Independent itinerary count from the signed calendar for this
        # appointment contract. This prediction never enters the decoder.
        moving_expected = [4 + dwell, 4, 6, 6, 2, 2]
        if control == RIM[3]:
            moving_expected[3] += 1
        assert [arms[0]["elapsed_by_owner"][owner] for owner in RIM] == moving_expected
        assert arms[0]["elapsed_by_owner"][SOURCE] == 0
        assert arms[1]["elapsed_by_owner"][SOURCE] == 24 + dwell
        assert arms[1]["total_source_clock_pulses"] == 24 + dwell
        panels.append({
            "added_initial_face_appointments": dwell, "extra_pulse_station": control,
            "events_kind_and_contact": [row[:2] for row in moving],
            "moving": arms[0], "parked": arms[1],
            "moving_minus_parked": arms[0]["total_source_clock_pulses"] - arms[1]["total_source_clock_pulses"],
        })
    assert bank.banks <= MAX_BANKS
    hops = [contact for kind, contact in panels[0]["events_kind_and_contact"] if kind == "exchange"]
    return {
        "release": packet["release"], "run": packet["run"], "manifest_sha256": manifest["manifestSha"],
        "camera_sha256": digest, "source": SOURCE, "rim": RIM, "formation_coin": 0,
        "station_protocol": "One reference pulse per booked exchange and per face appointment. "
                            "Sender holds custody until completed transfer. Staging and its adjoint use zero pulses.",
        "station_detector": {"seed": SEED, "trials_per_bank": SHOTS, "actual_banks": bank.banks,
                             "simultaneous_99pc_click_probability_halfwidth": CLICK_ERROR,
                             "halfwidth_bank_budget": MAX_BANKS, "local_integer_pulse_window": [0, MAX_INTERVAL],
                             "common_calibration_clicks_at_three_events": shared,
                             "local_pulses_per_reference_pulse": {k: str(v) for k, v in rates.items()}},
        "station_panels": panels, "carried_neutral_hand": [carried_comparison(hops, n) for n in (4, 9, 14)],
        "local_electric_hands": [field_clock_comparison(dwell) for dwell in (0, 5, 10)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    verify = parser.parse_args().verify
    encoded = json.dumps(study(), indent=2) + "\n"
    if verify:
        if RECEIPT.read_text() != encoded:
            raise ValueError("Fresh station, field or carried clock records differ")
        print("Verified local route clocks, custody, calibration and sensitivity controls.")
    else:
        print(encoded, end="")
