"""Unidirectional pulse trains and a final work comparison made by the tag itself."""

import argparse
from fractions import Fraction
import json
import math

import numpy as np

from .circuits import A, B, HERE, digest, driven, rim, rim_word, work
from .drive import CLOCK, OUT, WORK, advance, timer

FREQUENCIES = (0.2, 0.35, 0.5, 0.8, 1.2)
EPS = 0.0005
TARGET = HERE / "ramps.json"


def own(labels, field, holder, direction):
    ls, fs = labels.copy(), field.copy()
    path = [rim.TARGET[(holder + direction * k) % 10] for k in range(11)]
    assert ls[path[0]] == 5
    work.shift(ls, fs, path)
    assert ls == labels
    assert rim_word(fs) == [x + 3 * direction for x in rim_word(field)]
    return work.energy(fs) - work.energy(field)


def terminal(limit):
    chart = rim.load_chart()
    labels, ref, _ = work.assemble(chart, 0, "colour")
    entries = {}
    for sign in (-1, 1):
        stock, fs = labels.copy(), ref.copy()
        for i in range(limit + 1):
            n = sign * i
            armed = fs.copy()
            assert stock[rim.TARGET[n % 10]] == 5
            values = []
            for j in (0, 1, 2):
                a, b = [own(stock, armed, n, turn) for turn in (1, -1)]
                assert a + b == 10
                assert 3 * (a - b) == 2 * sum(rim_word(armed))
                assert (3 * a).denominator == (3 * b).denominator == 1
                values.append([int(3 * a), int(3 * b)])
                armed = driven(stock, armed, A, 1)
            entries[n] = [n, *values]
            work.shift(stock, fs, [rim.TARGET[n % 10], rim.TARGET[(n + sign) % 10]])
    # An empty target rim on the balanced preparation. Leave the lower
    # charge parked outside, and load only the neutral into the access port.
    branch = next(t for t in rim.prepare(chart, False) if t.left_at_birth == 5)
    fresh = dict.fromkeys(rim.TARGET + rim.REFERENCE, 0) | branch.stocks
    field = {e: branch.field.read(*e) if e in chart.edges else Fraction(0) for e in ref}
    path = rim.LOAD[1]
    work.shift(fresh, field, path)
    work.shift(fresh, field, path[-2::-1])
    assert fresh[rim.REFERENCE[0]] == 4 and not any(fresh[x] for x in rim.TARGET)
    blank = []
    for j in (0, 1, 2):
        base = work.energy(field)
        plus, minus = [
            work.energy(driven(fresh, field, B, side)) - base for side in (1, -1)
        ]
        assert 9 * (plus - minus) == 20 * j
        blank.append(int(9 * (plus - minus) / 2))
        field = driven(fresh, field, A, 1)
    return [entries[i] for i in range(-limit, limit + 1)], blank


def run(bank, target, bias, size, step, rate):
    cut = [i for i, row in enumerate(target) if abs(row[0]) <= size]
    ledger = np.array(bank)[cut, 1:].reshape(len(cut), 6, 2) / 18
    terminal_data = np.array([target[k][1:] for k in cut]) / 3
    odd = (terminal_data[:, :, 0] - terminal_data[:, :, 1]) / 2
    np.testing.assert_allclose(odd, -3 * ledger[:, 2:5, 1], atol=1e-13, rtol=0)
    assert np.allclose(odd[:, bias + 1] - odd[:, bias], -10 / 3)
    h = np.zeros((len(cut), len(cut)))
    h[np.arange(len(cut) - 1), np.arange(1, len(cut))] = -0.5
    systems = {
        j: np.linalg.eigh(h + h.T + np.diag(ledger[:, 2 + j + bias, 0]))
        for j in (-1, 0, 1)
    }
    initial = systems[0][1][:, 0]
    meters = np.column_stack((odd[:, bias], odd[:, bias + 1], ledger[:, 2 + bias, 1]))
    # These are probabilities of unfiltered winding words. A terminal read
    # then, and only then, sends the holder around the rim.
    packet = np.tile(initial.astype(complex), (2, 1))
    parked = packet.copy()
    errors, pulse_counts = [], []
    for i in reversed(range(round(64 / step))):
        u = (i + 0.5) * step
        p, width = timer(step * EPS * math.exp(-rate * u))
        pulse_counts.append(p)
        errors.append(abs(width / (step * EPS) - math.exp(-rate * u)))
        pre = np.full(2, (step - width) / 2)
        packet = advance(packet, systems[0], pre)
        for ix, side in enumerate((1, -1)):
            packet[ix] = advance(packet[ix : ix + 1], systems[side], np.array([width]))[
                0
            ]
            potential = (step - width) * ledger[:, 2 + bias, 0] + width * ledger[
                :, 2 + bias + side, 0
            ]
            parked[ix] *= np.exp(-1j * potential)
        packet = advance(packet, systems[0], pre)
    assert max(errors) < 3e-6
    np.testing.assert_allclose((abs(packet) ** 2).sum(1), 1, atol=1e-10, rtol=0)
    observed = (abs(packet) ** 2) @ meters
    stopped = (abs(parked) ** 2) @ meters
    np.testing.assert_allclose(stopped[0], stopped[1], atol=1e-12, rtol=0)
    return {
        "bias": bias,
        "spacing": step,
        "inverse_time": rate,
        "hits": pulse_counts,
        "max_duty_error_below": 3e-6,
        "tag_tag_with_final_writer_colour": np.rint(WORK * observed)
        .astype(int)
        .tolist(),
        "parked": np.rint(WORK * stopped).astype(int).tolist(),
    }


def collect():
    data = json.loads(OUT.read_bytes())
    table = data["shift_energy_and_odd_work_x18"]
    terminal_words, empty = terminal(48)
    readings = []
    for j in (0, 1):
        for rate in FREQUENCIES:
            for step in (0.25, 0.125):
                a, b = [run(table, terminal_words, j, n, step, rate) for n in (32, 48)]
                for key in ("tag_tag_with_final_writer_colour", "parked"):
                    np.testing.assert_allclose(a[key], b[key], rtol=0, atol=5)
                readings.append(b)
    return {
        "source_sha256": digest(OUT),
        "plan_sha256": digest(HERE / "RAMP_DESIGN.md"),
        "terminal_word_and_tag_work_x3": terminal_words,
        "empty_odd_colour_work_x9": empty,
        "terminal_owner": rim.TARGET,
        "pulse_scale": EPS,
        "clock_divisions": CLOCK,
        "work_divisions": WORK,
        "records": readings,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = collect()
    if opts.write:
        with TARGET.open("x") as output:
            output.write(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        saved = json.loads(TARGET.read_bytes())
        for x, y in zip(saved["records"], data["records"], strict=True):
            for key in ("tag_tag_with_final_writer_colour", "parked"):
                np.testing.assert_allclose(x.pop(key), y.pop(key), rtol=0, atol=6)
        assert saved == data
        print("Tag work, empty guide, pulse clocks and final writer contrast verified.")
