"""Test reciprocal timing and two closed comparison loops on four version-eight tips."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path

from ....read_beacon_evidence import unwrap_clicks
from .. import measure as m

HERE = Path(__file__).resolve().parent
CLOCK = m.HERE.parents[3] / "cosmology/beacon-clock-audit.json"
OUT = HERE / "readings.json"
O, A, B, C = 1597151118, 1597151106, 1597151119, 1597151113  # noqa: E741 -- observer O in the clock charts
STATIONS = (O, A, B, C)
LAST = 8


def receiver_mark_reader(sample):
    rows = sample["sampled"]
    owners = [u for u, _, _ in rows]
    ix = {u: i for i, u in enumerate(owners)}
    ports = [[(slot, ix[v]) for slot, v in links if v in ix] for _, _, links in rows]
    words, _, _ = m.kernel.run(
        ports, [load for _, load, _ in rows], "descending", reference_digest=False
    )

    def mark(path, start):
        shared = -1
        for k, (u, v) in enumerate(zip(path, path[1:])):
            snap = words[ix[v]][start + k + 1]
            shared &= next(
                (
                    mask
                    for _, source, previous, mask in snap.deliveries
                    if source == ix[u] and previous == start + k
                ),
                0,
            )
        if shared:
            reporter = (shared & -shared).bit_length() - 1
            bit = 1 << reporter
            value = rows[reporter][1]
            for k, u in enumerate(path):
                record = words[ix[u]][start + k]
                assert record.known & bit
                assert (
                    int(bool(record.one & bit)) + 2 * int(bool(record.two & bit))
                    == value
                )
            return {
                "origin": owners[reporter],
                "load": value,
                "matching_origins": shared.bit_count(),
            }
        return None

    return mark


def witness(intervals):
    """Intersect all clocks at each sample and solve the two affine inequalities."""
    lower = [max(lo for lo, _ in interval) for interval in intervals]
    upper = [min(hi for _, hi in interval) for interval in intervals]
    assert all(lo <= hi for lo, hi in zip(lower, upper))
    pairs = [(u, v) for v in range(len(lower)) for u in range(v)]
    low = max((lower[v] - upper[u]) / (v - u) for u, v in pairs)
    high = min((upper[v] - lower[u]) / (v - u) for u, v in pairs)
    assert 0 < low <= high
    slope = (low + high) / 2
    offset = (
        max(lo - i * slope for i, lo in enumerate(lower))
        + min(hi - i * slope for i, hi in enumerate(upper))
    ) / 2
    margin = min(
        min(offset + i * slope - lo, hi - offset - i * slope)
        for i, (lo, hi) in enumerate(zip(lower, upper))
    )
    assert margin > 0
    return {
        "slope_interval": [low, high],
        "slope": slope,
        "offset": offset,
        "smallest_interior_margin": margin,
    }


def run(archive=False):
    sample = json.loads(m.SAMPLE.read_bytes())
    if archive:
        assert json.loads(json.dumps(m.aperture(m.st.DEFAULT))) == sample
    mark = receiver_mark_reader(sample)
    clock = json.loads(CLOCK.read_bytes())
    inst = clock["passive_instrument"]
    epsilon = inst["simultaneous_99_percent_per_phase_error_radians"]
    hands = {
        (p["key_offset"], p["pulses_per_commit"]): unwrap_clicks(
            p["clicks"][: LAST + 1], inst["independent_copies_per_quadrature"]
        )
        for p in inst["clock_panels"]
    }
    phase = {u: hands[u, 2 if u == O else 1] for u in STATIONS}

    def bracket(i, j, s, wait=0):
        path = (i, j) if O in (i, j) else (i, O, j)
        d = len(path) - 1
        arrive, depart, end = s + d, s + d + wait, s + 2 * d + wait
        assert end <= LAST
        out, back = mark(path, s), mark(path[::-1], depart)
        if out and back:
            return {
                "from": i,
                "turn": j,
                "versions": [s, arrive, depart, end],
                "out": out,
                "back": back,
            }

    def mid(station, v, w):
        return (phase[station][v] + phase[station][w]) / 2

    # Only six direct brackets determine the three chart changes.
    gains = {O: 1.0}
    offsets = {O: -phase[O][0]}
    training = []
    for j in STATIONS[1:]:
        first, last = bracket(O, j, 0), bracket(O, j, 6)
        assert first and last
        training.extend((first, last))
        g = (mid(O, 6, 8) - mid(O, 0, 2)) / (phase[j][7] - phase[j][1])
        assert g > 0
        gains[j] = g
        offsets[j] = offsets[O] + mid(O, 0, 2) - g * phase[j][1]

    def read(b):
        i, j = b["from"], b["turn"]
        start, arrive, depart, end = b["versions"]
        tm = gains[i] * mid(i, start, end) + offsets[i]
        calibrated_turn = gains[j] * mid(j, arrive, depart) + offsets[j]
        turn_start = gains[j] * phase[j][arrive] + offsets[j]
        duration = gains[j] * (phase[j][depart] - phase[j][arrive])
        half_span = gains[i] * (phase[i][end] - phase[i][start]) / 2
        return {
            **b,
            "midpoint_residual": tm - calibrated_turn,
            "phase_box_bound": (gains[i] + gains[j]) * epsilon,
            "uncorrected_arrival_residual": tm - turn_start,
            "half_span": half_span,
            "wait_corrected_range": half_span - duration / 2,
        }

    checks, absent = [], []
    for i, j in permutations(STATIONS, 2):
        hop = 1 if O in (i, j) else 2
        starts = range(LAST - 2 * hop + 1)
        for s in starts:
            b = bracket(i, j, s)
            if b:
                if b not in training:
                    checks.append(read(b))
            else:
                absent.append([i, j, s])
    assert all(abs(b["midpoint_residual"]) <= b["phase_box_bound"] for b in checks)
    by = {(b["from"], b["turn"], b["versions"][0]): b for b in checks}
    distances = []
    for j in (B, C):
        for s in range(5):
            long = by[A, j, s]
            front = read(bracket(A, O, s))
            back = read(bracket(O, j, s + 1))
            residual = long["half_span"] - front["half_span"] - back["half_span"]
            bound = (2 * gains[A] + gains[O]) * epsilon
            assert abs(residual) <= bound
            distances.append(
                {
                    "to": j,
                    "start": s,
                    "two_hop": long["half_span"],
                    "two_spokes": [front["half_span"], back["half_span"]],
                    "difference": residual,
                    "bound": bound,
                }
            )
    control = read(bracket(A, B, 0, wait=1))
    assert abs(control["midpoint_residual"]) < control["phase_box_bound"]
    assert abs(control["uncorrected_arrival_residual"]) > control["phase_box_bound"]
    # Estimate the third edge independently, using real two-hop brackets. Now
    # compose centre -> A -> other leaf -> centre, including both fitted gains.
    cycles = []
    for j in (B, C):
        first, last = by[A, j, 0], by[A, j, 4]
        x0, x1 = mid(A, 0, 4), mid(A, 4, 8)
        y0, y1 = phase[j][2], phase[j][6]
        alpha = (y1 - y0) / (x1 - x0)
        beta = y0 - alpha * x0
        assert alpha > 0
        # On the interpolated domain the closure error is a convex combination
        # of the two endpoint discrepancies, both covered by the endpoint box.
        bound = max(b["phase_box_bound"] for b in (first, last))
        rows = []
        for v in (3, 4, 5):
            root = mid(O, v - 1, v + 1) + offsets[O]
            hand_a = (root - offsets[A]) / gains[A]
            assert x0 < hand_a < x1
            hand_j = alpha * hand_a + beta
            returned = gains[j] * hand_j + offsets[j]
            assert abs(returned - root) <= bound
            rows.append(
                {
                    "root_local_version": v,
                    "root_mark": root,
                    "predicted_leaf_phase": hand_j,
                    "closure_residual": returned - root,
                }
            )
        cycles.append(
            {
                "loop": [O, A, j, O],
                "chord_gain": alpha,
                "chord_offset": beta,
                "closure_gain": gains[j] * alpha / gains[A],
                "bound": bound,
                "checks": rows,
            }
        )
    # Change only the final B->O clock convention, using *actual* central
    # one-pulse counts at the very same two training brackets.
    low_hand = hands[O, 1]
    low_first, low_last = ((low_hand[i] + low_hand[i + 2]) / 2 for i in (0, 6))
    low_gain = (low_last - low_first) / (phase[B][7] - phase[B][1])
    low_offset = low_first - low_hand[0] - low_gain * phase[B][1]
    normal = cycles[0]["checks"][1]
    mixed = low_gain * normal["predicted_leaf_phase"] + low_offset - normal["root_mark"]
    assert abs(mixed) > cycles[0]["bound"]
    intervals = [
        [
            (
                gains[u] * (phase[u][v] - epsilon) + offsets[u],
                gains[u] * (phase[u][v] + epsilon) + offsets[u],
            )
            for u in STATIONS
        ]
        for v in range(LAST + 1)
    ]
    return {
        "release": sample["release"],
        "manifests_sha256": sample["manifests_sha256"],
        "inputs_sha256": {
            p.name: sha256(p.read_bytes()).hexdigest() for p in (m.SAMPLE, CLOCK)
        },
        "clock_source": clock["source"],
        "native_journal_sha256": clock["archive"]["journal_sha256"],
        "reference_station": O,
        "leaf_stations": STATIONS[1:],
        "last_local_version": LAST,
        "copies_per_quadrature": inst["independent_copies_per_quadrature"],
        "joint_99_percent_native_phase_error": epsilon,
        "gains": gains,
        "offsets": offsets,
        "training": training,
        "held_checks": checks,
        "unavailable_brackets": absent,
        "comparison_loops": cycles,
        "range_composition": distances,
        "one_commit_turnaround": control,
        "unannounced_reference_hand_change": {
            "loop": [O, A, B, O],
            "normal_cycle": normal,
            "closing_edge_single_pulse_gain": low_gain,
            "closing_edge_single_pulse_offset": low_offset,
            "substituted_loop_residual": mixed,
            "double_duty_bound": cycles[0]["bound"],
        },
        "simultaneous_linear_stamp_witness": witness(intervals),
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument(
        "--archive", action="store_true", help="also verify both mounted cuts"
    )
    args.add_argument("--write", action="store_true")
    opts = args.parse_args()
    result = json.dumps(run(opts.archive), indent=2, allow_nan=False) + "\n"
    if opts.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text() == result
    print("Four-station calibration and both controls verified.")
