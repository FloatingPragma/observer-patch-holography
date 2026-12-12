"""Reversible writes on the occupied, winding-sensitive Level 202 ring."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from ...row_02.charged_recoil_grating import closed_rims as rim
from ...row_12.flux_period import measure as work
from ...row_04.released_phase import WIRING

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
A = work.COLOUR_PATH
B = [1557806171, 1557806168, 1557806192, 1557806148, *A[1:]]
ZERO = [rim.REFERENCE[0], rim.TARGET[0]]
RING = [*rim.TARGET, rim.TARGET[0]]
WIRING_KEYS = "oriented_gates_owner_peer_slots_rank_receipts_flux"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs():
    manifest = ROOT / "runs/level202-r7904/manifest.json"
    gates = rim.HERE / "closed-enrollment.json"
    earlier = work.HERE / "readings.json"
    lines = HERE.parents[1] / "row_02/stationary_recoil_lines/readings.json"
    assert digest(manifest) == rim.MANIFEST
    enrollment, wire, prior, isolated = (
        json.loads(p.read_bytes()) for p in (gates, WIRING, earlier, lines)
    )
    assert wire["manifestSHA256"] == rim.MANIFEST
    assert all(
        r["manifest_sha256"] == rim.MANIFEST for r in [enrollment, isolated, prior]
    )
    assert [r[:2] for r in enrollment[WIRING_KEYS]] == [
        list(e) for e in rim.enrolled_edges()
    ]
    assert prior["colour_access_gates_slots_rank_receipts_flux"] == (
        work.colour_access_records(enrollment)
    )
    assert all(r[4] > 0 for r in enrollment[WIRING_KEYS])
    assert all(e["rank"] > 0 for e in wire["edges"])
    links = {work.oriented(row[:2])[0] for row in enrollment[WIRING_KEYS]}
    links.update((e["a"], e["b"]) for e in wire["edges"])
    for path in (A, B, ZERO, RING):
        for p, q in zip(path, path[1:]):
            assert work.oriented((p, q))[0] in links
    assert wire["source"]["rank"] == 49
    return {
        "release": prior["release"],
        "manifest_sha256": rim.MANIFEST,
        "wiring_sha256": digest(WIRING),
        "ring_sha256": digest(gates),
        "electric_sha256": digest(ROOT / "electric.py"),
        "comparison_sha256": [digest(lines), digest(earlier)],
        "ground_beat": isolated["inferred_beat_frequency"],
        "biased_beat": [
            n / 1e9
            for n in prior["transported_clock_predictions"][1]["clock_gap_nanounits"]
        ],
        "paths": [A, B, ZERO, RING],
    }


def turn(labels, field, path, sign):
    """Tour with colour. Reverse all nonwriter motion using the neutral."""
    assert sign in (-1, 1)
    before = labels.copy()
    for rail, direction in [(path, sign), (ZERO, -sign)]:
        work.shift(labels, field, rail)
        work.shift(labels, field, RING[::direction])
        work.shift(labels, field, rail[::-1])
    assert labels == before


def rim_word(field):
    return [int(s * field[e]) for e, s in map(work.oriented, rim.loop(rim.TARGET))]


def driven(labels, field, path, direction):
    ls, fs = labels.copy(), field.copy()
    turn(ls, fs, path, direction)
    expected = field.copy()
    for e, sign in map(work.oriented, rim.loop(rim.TARGET)):
        expected[e] -= direction * sign
    assert fs == expected
    return fs


def read(size):
    """Read actual bond shift work of either colour on every occupied word."""
    records = inputs()
    chart = rim.load_chart()
    labels, reference, _ = work.assemble(chart, 0, "colour")
    base = work.energy(reference)
    assert labels[A[0]] == labels[B[0]] == 1 and labels[ZERO[0]] == 4
    bank = {}
    for sign in (1, -1):
        ls, fs = labels.copy(), reference.copy()
        for step in range(size + 1):
            n = sign * step
            d = {}
            assert ls[rim.TARGET[n % 10]] == 5 and sum(rim_word(fs)) == 3 * n
            for bias in range(-2, 4):
                offset = fs.copy()
                for _ in range(abs(bias)):
                    turn(ls, offset, A, 1 if bias > 0 else -1)
                assert sum(rim_word(offset)) == 3 * n - 10 * bias
                value = work.energy(offset)
                changes = []
                for path in (B, A):
                    plus, minus = (
                        work.energy(driven(ls, offset, path, j)) - value
                        for j in (1, -1)
                    )
                    assert plus + minus == F(10, 9)
                    changes.append((plus - minus) / 2)
                assert changes[0] == changes[1] == F(10 * bias - 3 * n, 9)
                d[bias] = (value - base, changes[0])
            for j in range(-1, 3):
                assert (d[j + 1][1] - d[j - 1][1]) / 2 == F(10, 9)
            bank[n] = d
            a, b = rim.TARGET[n % 10], rim.TARGET[(n + sign) % 10]
            work.shift(ls, fs, [a, b])
    # Every entry in eighteenths of a work unit, indexed by bias -2 through 3.
    rows = []
    for n in range(-size, size + 1):
        row = [18 * x for pair in bank[n].values() for x in pair]
        assert all(x.denominator == 1 for x in row)
        rows.append([n] + [int(x) for x in row])
    records["shift_energy_and_odd_work_x18"] = rows
    return records
