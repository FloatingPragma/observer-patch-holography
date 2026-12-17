"""Fixed planar comparisons on the seven-holder experiment.

An anonymous pulse selects one row of a surface calibration. Each station
acts with one fixed repeat-until-decision rule. Neither the mark's depth
nor a third coordinate is an input to that rule.
"""

import json
from math import sqrt

import numpy as np

from ..conformal_path import normal_translation as nt
from . import (
    aligned,
    pulse_source,
    reply_chart,
)
from . import (
    pulse_locations as reader,
)
from . import (
    reply_pulse as rp,
)
from .registration import HERE, digest

# E,F,D form the calibration triangle. A,B,C,G are held out.
REFERENCE = [4, 5, 3]
HOLD = [0, 1, 2, 6]
RESOLUTION = 2 / sqrt(3)
ANGLES = 192
PASS = 1 / 24
SEED = 202612152


def plane(src, board, bank):
    # One calibrated surface separation per pair of labelled pilots.
    x = reader.project(src, board, bank)[0][np.searchsorted(board[0], rp.NAMES)]
    delta = (x[:, None] - x) / RESOLUTION
    # Two independent planar contractions, each with exponential frequency
    # response. Integrate radial frequency first. No normal mode here.
    t = (np.arange(ANGLES) + bank / 2) * (2 * np.pi / ANGLES)
    angular = delta @ np.stack((np.cos(t), np.sin(t)))
    result = (1 / (1 - 1j * angular)).mean(axis=2) ** 2
    assert abs(result.imag).max() < 1e-12
    return result.real


def receiver_input(bank, data, calibration, names):
    labels, _, _ = reader.decode(calibration, names, data["banks"][bank]["tapes"])
    rows = []
    for n, tape in enumerate(data["banks"][bank]["single"]):
        lab, freq, units = reader.single_data(labels, tape, n)
        rows.append(
            [
                [rp.NAMES.index(i), v, float(x) / 2**n]
                for i, v, x in zip(lab, freq, units, strict=True)
            ]
        )
    return rows


def repeats(table, rows):
    # Given a pulse, test one station at a time. The success probability
    # is constant and the failure probability uses only the local planar
    # calibration. On neither answer, a fresh copy is required.
    p = PASS
    loss = p * (1 / table - 1)
    assert loss.min() > -1e-12 and loss.max() + p <= 1 + 1e-12
    rates = np.zeros((len(rows), len(table), 2))
    for j, samples in enumerate(rows):
        for label, raw, dyadic in samples:
            rates[j] += loss[label, :, None] * np.array([raw, dyadic])
    return p / (p + rates), 1 / p


def counters(table, rows, bank):
    # One independent gate per station using the recorded mark samples.
    # Only the pulse's surface calibration is queried. The processor
    # retains counts of pass and fail, including a total of all retries.
    gen = np.random.default_rng(SEED + bank)
    tally = np.zeros((len(rows), len(table), 3), np.int64)
    for j, samples in enumerate(rows):
        for i, freq, _ in samples:
            for station, r in enumerate(table[i]):
                fail = max(PASS * (1 / r - 1), 0.0)
                assert PASS + fail < 1
                tally[j, station] += gen.multinomial(
                    round(freq * pulse_source.SAMPLES), [PASS, fail, 1 - PASS - fail]
                )
    assert (tally.sum(axis=2) == pulse_source.SAMPLES).all()
    return tally


def locate(values):
    # Only the three reference station replies and their planar triangle.
    # F and D have ordinates +sqrt(3)/2 and -sqrt(3)/2 with E at zero.
    e, f, d = (1 / values - 1).T
    x = 1 + e - (f + d) / 2
    y = (d - f) / (2 * sqrt(3))
    h2 = e - x * x - y * y
    assert min(h2) > -1e-10
    h2[abs(h2) < 1e-10] = 0
    return np.column_stack((x, y, np.sqrt(h2)))


def infer(table, rows):
    # Two independent draws in each cell of the matrix of reciprocal
    # readings. Cross pairs include no 3D coordinates or reference labels.
    raw = np.zeros((len(rows), len(table)))
    for j, samples in enumerate(rows):
        for label, _, probability in samples:
            raw[j, label] = probability
    pair = raw @ (1 / table) @ raw.T - 1
    height2 = pair.diagonal() / 2
    assert height2.min() > -1e-10
    height2[abs(height2) < 1e-10] = 0
    product = np.sqrt(height2[:, None] * height2)
    return height2, 1 / (1 + pair - 2 * product), 1 / (1 + pair + 2 * product)


def verify_filters(bank, position):
    # Independent spectral comparison, after receiving only the three
    # fixed station replies. This checks the conditional translation
    # formula of the paper on the reconstructed settings.
    two, four = (nt.waves(k, 16, nt.SEEDS[bank] + k) for k in (2, 4))
    pairs = []
    for i, x in enumerate(position):
        for y in position[: i + 1]:
            even, odd = nt.compare((x[0] - y[0], x[1] - y[1], 0, x[2], y[2]), two, four)
            pairs.append((even.real, odd.real))
    return np.array(pairs)


def run():
    chart = reply_chart.board()
    record = json.loads(pulse_source.FILE.read_bytes())
    src, d = aligned.read()
    assert (
        record["manifest_sha256"]
        == src["manifest_sha256"]
        == chart.meta["manifest_sha256"]
    )
    board = aligned.patch(d)
    signals = np.rint(rp.GRID * rp.lookup(chart, rp.pool(chart), rp.RELAYS))
    results = []
    points = []
    for bank in range(2):
        table = plane(src, board, bank)
        samples = receiver_input(bank, record, signals[:, bank], board[0])
        answers, expected_max = repeats(table, samples)
        tally = counters(table, samples, bank)
        resolved = tally[:, :, :2].sum(axis=2)
        rate = tally[:, :, 0] / resolved
        assert (resolved >= 10000).all()
        raw, pos = (locate(answers[:, REFERENCE, j]) for j in range(2))
        # The same inverse places the other planar stations from their own
        # pilot readings, without the mark data.
        anchors = locate(table[HOLD][:, REFERENCE])
        assert (anchors[:, 2] == 0).all()
        compare = 1 / (1 + np.sum((pos[:, None] - anchors) ** 2, axis=-1))
        assert np.max(abs(compare - answers[:, HOLD, 1])) < 1e-11
        height2, all_pairs, opposite = infer(table, samples)
        assert np.max(abs(height2 - pos[:, 2] ** 2)) < 1e-11
        assert (
            np.max(
                abs(all_pairs - 1 / (1 + np.sum((pos[:, None] - pos) ** 2, axis=-1)))
            )
            < 1e-11
        )
        idx = np.tril_indices(len(pos))
        tests = verify_filters(bank, pos)
        direct = np.max(abs(tests.sum(axis=1) - all_pairs[idx]))
        reverse = np.max(abs(tests[:, 0] - tests[:, 1] - opposite[idx]))
        simple = np.mean(table[[4, 5], 4])
        assert abs(simple - 3 / 4) < 1e-10 and abs(answers[1, 4, 1] - 2 / 3) < 1e-10
        assert abs(answers[2, 4, 1] - 4 / 9) < 1e-10
        points.append(pos)
        results.append(
            {
                "receiver": rp.CENTRES[bank],
                "pulse_gate_seed": SEED + bank,
                "pass_fail_retry": tally.tolist(),
                "resolved_minimum": int(resolved.min()),
                "max_counter_error": round(
                    float(abs(rate - answers[:, :, 1]).max()), 10
                ),
                "E_rates": rate[1:3, 4].round(10).tolist(),
                "plane": table.round(10).tolist(),
                "regularized_answers": answers[:, :, 1].round(10).tolist(),
                "largest_raw_error": round(
                    float(abs(answers[:, :, 0] - answers[:, :, 1]).max()), 10
                ),
                "start_to_stop_two": pos[:3].round(10).tolist(),
                "raw_height": raw[:, 2].round(9).tolist(),
                "height_square_from_pairs": height2.round(10).tolist(),
                "max_expected_draws": round(expected_max, 8),
                "full_spectral_error": round(float(direct), 10),
                "reversed_spectral_error": round(float(reverse), 10),
                "same_width_self": round(float(all_pairs[2, 2]), 10),
                "opposite_width_self": round(float(opposite[2, 2]), 10),
            }
        )
    assert np.max(abs(points[0] - points[1])) < 1e-10
    # Open the original movement estimate after both field-only fits.
    mark = json.loads((HERE / "pulse_locations.json").read_bytes())
    x = np.array(mark["path_stops_b"])
    assert np.max(abs(((x - x[0]) / RESOLUTION) - points[0])) < 1e-8
    return {
        "manifest_sha256": record["manifest_sha256"],
        "tapes_sha256": digest(pulse_source.FILE),
        "held_stations": HOLD,
        "resolution_b": RESOLUTION,
        "other_anchor_readings_per_bank": 28,
        "samples_per_spectral_branch": 2**16,
        "teams": results,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
