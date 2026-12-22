"""Replay fixed clock conversions and recorded terminal click standards."""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
import gzip
import json
from math import atan2, ceil, cos, floor, pi, sin
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import reference
from ...observer_atlas.smart_batch.records import counts, radius
from ...row_11.native_face_census.measure import faces
from .coverage import STEPS, compatible, maximum
from .global_bound import cover

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json"
CENTER = HERE.parents[1] / "submission_readiness/new_material/archive_data/center.records.json"
PHASES = HERE.parent / "collective_block_clocks/records.json.gz"
CENTER_HASH = "6410ef579b976b896acb78f245e57b56a9f3ab054d9ba98ba051248376a58b1a"
PHASE_HASH = "7d86564af4000d80bee3c0b7403b6722ba4f1415121bf79197e50e13cee51fff"
SHOTS = 2**43
SCALE = 10**9


def read_bound(path, expected):
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Source digest differs: {path.name}")
    return data


def phase(book, expected):
    pairs = book["ramsey_counts"]
    if len(pairs) != 2 or any(len(pair) != 2 or sum(pair) != SHOTS
                               or any(type(n) is not int or n < 0 for n in pair)
                               for pair in pairs):
        raise ValueError("Invalid Ramsey counts")
    x, y = [(a-b)/SHOTS for a, b in pairs]
    angle = atan2(y, x)
    # A signed quadrature is twice its observed binary proportion minus one.
    margin = radius(SHOTS)
    if max(abs(x-cos(expected)), abs(y-sin(expected))) > 2*margin:
        raise ValueError("Ramsey quadratures disagree with the native rotation")
    error = 4*margin
    if not 0 < angle-error < angle+error < pi:
        raise ValueError("Phase branch unresolved on this pinned panel")
    if not angle-error <= expected <= angle+error:
        raise ValueError("Native phase outside the measured interval")
    return angle-error, angle+error


def visits(clock, reference_angle):
    a, b = phase(clock["one"], reference_angle)
    c, d = phase(clock["block"], 10*reference_angle)
    return c/b, d/a


def scaled(interval):
    return floor(SCALE*interval[0]), ceil(SCALE*interval[1])


@lru_cache(maxsize=270)
def turn(edge_index, negative):
    edge = reference.mv.LABELLING[edge_index]
    return sum(reference.operators(*edge, negative, 8))


def native_words(row, face, index, sectors=(1, 0, 0)):
    """Chronological products of the five incident internal visits per port."""
    if row["sweep"] != index+1 or len(row["sign_banks"]) != 33:
        raise ValueError("Wrong booking date or width")
    turns = [np.eye(3) for _ in face]
    for j in (reversed(range(30)) if index % 2 else range(30)):
        edge = reference.mv.LABELLING[j]
        for k, (port, bit) in enumerate(zip(face, sectors, strict=True)):
            if port in edge:
                sector = slice(3*bit, 3*bit+3)
                rotor = turn(j, row["sign_banks"][j].bit_count())[sector, sector]
                turns[k] = rotor @ turns[k]
    return turns


def tick_counts(first, second, station, ports):
    label = "click_word_" + station
    return tuple(((first[label] >> p) & 1) + ((second[label] >> p) & 1) for p in ports)


def rotation_angle(rotor):
    np.testing.assert_allclose(rotor.imag, 0, atol=2e-12, rtol=0)
    np.testing.assert_allclose(np.linalg.det(rotor), 1, atol=2e-12, rtol=0)
    np.testing.assert_allclose(rotor.T @ rotor, np.eye(3), atol=2e-12, rtol=0)
    return float(np.arccos(np.clip((rotor.trace().real-1)/2, -1, 1)))


def terminal_work(release, ports, history, incoming, timing, factor):
    """Reprice the retained output rungs on their own local clear clocks."""
    date = release["sweep"]
    if tuple(release["face"]) != ports:
        raise ValueError("Release addresses differ from the clock enrollment")
    # A mark at the third port leaves the first two clear. The source carries
    # the original marked ruler with the mark; clear analyzers stay at their ports.
    home, receiver, destination = ports
    first, second = [native_words(history[i], (home,), i, (0,))[0] for i in (date-1, date)]
    angle = rotation_angle(second @ first)
    raw, bands = [], []
    for seed, previous, watches in zip((24017901, 24017902), incoming, timing, strict=True):
        rng = np.random.default_rng(seed)
        banks = [counts(rng, [(1+h)/2, (1-h)/2], SHOTS).tolist() for h in (cos(angle), sin(angle))]
        lo, hi = phase({"ramsey_counts": banks}, angle)
        a, b = watches[0]
        bands.append([previous[0], scaled((lo/b, hi/a)), previous[1]])
        raw.append(banks)
    work = {}
    for name, weight in (("nominal", Fraction(1)), ("trigger_stretch", 1/factor)):
        work[name] = {}
        for m, a, b in STEPS:
            work[name][f"{m},{a},{b}"] = [
                [floor(weight*(a*q+b*r)-m*P), ceil(weight*(a*Q+b*R)-m*p)]
                for (p, P), (q, Q), (r, R) in bands
            ]
    arm_counts = {}
    for name, arm in release["arms"].items():
        draws = arm["draws_first_refusal_then_words"]
        counts_by_step = {key: [0, 0] for key in work["nominal"]}
        for j, (_, levels, crossing, shifts) in enumerate(arm["phase_and_energy_words"], 1):
            if crossing and 3 <= levels[2] < 5 and all(v in (1, 2) for v in levels[:2]):
                m, a, b = 5-levels[2], levels[0], levels[1]
                if shifts != [-m, a, b, 0]:
                    raise ValueError("Reported rung shifts differ from the terminal levels")
                for station, bank in enumerate(draws):
                    counts_by_step[f"{m},{a},{b}"][station] += bank[j]
        if list(map(sum, zip(*counts_by_step.values()))) != arm["observed_joined"]:
            raise ValueError("Terminal-address decoder disagrees with the joined record count")
        arm_counts[name] = counts_by_step
    return {"sweep": date, "marked_from_to": [home, destination], "clear_ports": [home, receiver],
            "clear_home_ramsey_counts": raw, "rates_times_1e9": bands,
            "work_times_1e9": work, "joined_counts_by_step": arm_counts}


def check_face(book, ports):
    if tuple(book["triangle"]) != ports or len(book["clocks"]) != 2:
        raise ValueError("Spectra attached to different ports or stations")


def check_sample(sample, source):
    """Compare the direct packed-archive query with the published centre cut."""
    owner, = source["owners"]
    dates = (1, 179, 1000)
    expected = dict(source, owners=[dict(owner, history=[owner["history"][date-1] for date in dates])])
    if json.dumps(sample, sort_keys=True) != json.dumps(expected, sort_keys=True):
        raise ValueError("Direct range query differs from the enrolled centre records")


def acquire(archive=CENTER, range_sample=None):
    history_file = json.loads(read_bound(archive, CENTER_HASH))
    if range_sample is not None:
        check_sample(json.loads(range_sample.read_text(encoding="utf-8-sig")), history_file)
    source = json.loads(gzip.decompress(read_bound(PHASES, PHASE_HASH)))
    owner, = history_file["owners"]
    word = owner["sector_word"]
    ports = tuple(faces(word.bit_length()-1)[0])
    history = owner["history"]
    books = source["compared"]["centre"]["windows_by_address"]
    if (word != 1 << ports[0] or len(history) != 1000 or
            set(books) != {str(i) for i in range(1, 1000)} or source["clock_trials"] != SHOTS):
        raise ValueError("Wrong enrolled face, calendar or shot count")
    clock_rotor = sum(reference.operators(0, 1, 1, 8))[3:, 3:]
    reference_angle = float(np.arccos((clock_rotor.trace().real-1)/2))
    timing = [[visits(c, reference_angle) for c in station]
              for station in source["timing_banks_marked_then_both_clear"]]
    daily = [native_words(row, ports, i) for i, row in enumerate(history)]
    groups, panel, flags = [], [], Counter()
    date_records, all_rates, separate = [], [], []
    for date in range(1, len(history)):
        book = books[str(date)]
        check_face(book, ports)
        actual = [rotation_angle(after @ before)
                  for before, after in zip(daily[date-1], daily[date], strict=True)]
        rate_bounds, outcomes = [], []
        for station, node, watches in zip("AB", book["clocks"], timing, strict=True):
            angles = [phase(raw, truth) for raw, truth in zip(node["phase_banks"], actual, strict=True)]
            rate_bounds.append([scaled((lo/b, hi/a)) for (lo, hi), (a, b)
                                in zip(angles, watches, strict=True)])
            ticks = tick_counts(history[date-1], history[date], station, ports)
            matches = None
            if min(ticks) > 0:
                matches = compatible([scaled(angle) for angle in angles],
                                     Fraction(ticks[0], ticks[1]), Fraction(ticks[0], ticks[2]))
            outcomes.append([ticks, matches])
        joint = [None if s is None else set(tuple(v) for v in s) for _, s in outcomes]
        if any(s is None for s in joint):
            decision = "both_stalled" if joint == [None, None] else "one_stalled"
        elif joint[0] & joint[1]:
            decision = "common_overlap"
        elif joint[0] or joint[1]:
            decision = "unshared_overlap"
        else:
            decision = "both_exclude"
        flags[decision] += 1
        date_records.append(outcomes)
        panel.append([(min(a[0], b[0]), max(a[1], b[1]))
                      for a, b in zip(*rate_bounds, strict=True)])
        all_rates.append(panel[-1])
        separate.append(rate_bounds)
        if len(panel) == 9:
            n, (left, right) = maximum(panel)
            admitted = [date-8+k for k, rates in enumerate(panel) if compatible(rates, left, right)]
            if len(admitted) != n:
                raise ArithmeticError("Independent witness evaluation disagrees with the sweep")
            groups.append({"first": date-8, "max": n, "weights": [str(left), str(right)],
                           "eligible_at_witness": admitted})
            panel = []
    if panel:
        raise ValueError("Incomplete partition")
    result = cover(all_rates)
    witness = tuple(map(Fraction, result["witness"]))
    supported = {}
    for date, (first, second) in enumerate(separate, 1):
        common = (set(map(tuple, compatible(first, *witness))) &
                  set(map(tuple, compatible(second, *witness))))
        if common:
            supported[str(date)] = sorted(common)
    result["same_steps_at_witness_both_stations"] = supported
    shared_rates = [[(max(a[0], b[0]), min(a[1], b[1]))
                     for a, b in zip(first, second, strict=True)] for first, second in separate]
    shared_cover = cover(shared_rates)
    # The source chose the timing stretch on its joined trigger. Keep it
    # fixed when testing every other date against the two independent banks.
    trigger = source["closest_centre_pair"]
    date = trigger["first_sweep"]
    delta, a, b = trigger["signed_rung_changes"]
    step = [-delta, a, b]
    factor = Fraction(str(trigger["false_timing_resonance"]["planted_clear_timing_factor"]))
    if factor <= 0 or source["joined_release"]["sweep"] != date:
        raise ValueError("Missing time standard on the enrolled joined trigger")
    admitted = {str(i): steps for i, rates in enumerate(shared_rates, 1)
                if (steps := compatible(rates, 1/factor, 1/factor))}
    if step not in admitted.get(str(date), []):
        raise ValueError("Source time standard fails its positive control")
    fixed = {"trigger_date": date, "trigger_steps": step, "clear_duration_ratio": str(factor),
             "same_trigger_steps_elsewhere": [int(k) for k, v in admitted.items()
                                              if int(k) != date and step in v],
             "any_steps": admitted}
    terminal = terminal_work(source["joined_release"], ports, history, separate[date-1], timing, factor)
    return {"archive_sha256": CENTER_HASH, "phase_receipt_sha256": PHASE_HASH, "terminal_work": terminal,
            "owner": str(owner["owner"]), "ports": list(ports), "groups": groups,
            "grouped_upper_bound": sum(g["max"] for g in groups), "global_cover": result,
            "shared_rate_cover": shared_cover, "trigger_clock_control": fixed,
            "click_outcomes_by_date_A_B": date_records, "click_decisions": dict(flags)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=CENTER)
    parser.add_argument("--range-sample", type=Path, help="Centre query for sweeps 1, 179, 1000")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = acquire(args.archive, args.range_sample)
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True) + "\n"
    if args.write:
        RECEIPT.write_text(raw, encoding="utf-8", newline="\n")
    elif raw != RECEIPT.read_text(encoding="utf-8"):
        raise SystemExit("Clock-transfer receipt differs")
    print("Station hull:", result["global_cover"]["upper"],
          "Common rates:", (result["shared_rate_cover"]["attained"], result["shared_rate_cover"]["upper"]),
          "Archived click clocks:", result["click_decisions"])


if __name__ == "__main__":
    main()
