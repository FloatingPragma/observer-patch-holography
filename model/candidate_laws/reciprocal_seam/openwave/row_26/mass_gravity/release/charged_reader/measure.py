"""Use a released charge to interrogate the parity-weighed dimer on its own guide."""

import argparse
from collections import deque
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from functools import cache
from struct import pack_into, unpack_from
from math import asin, ceil, floor, log, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...stress.strain import ranging as g, spectroscopy as spec
from ...common_geometry.matter import probe

HERE = Path(__file__).resolve().parent
RAILS = probe.HERE / "probe.json"
T = 0.75
SHOTS = 2**24
# 3 panels, 3 pulse settings, 2 source parities, 2 endpoint readouts
# and six local clock records of eight probabilities per panel.
OBSERVATIONS = 3 * (3 * 2 * 2 + 6 * 8 + 2 * 2)
ERR = sqrt(log(2 * OBSERVATIONS / 0.01) / (2 * SHOTS))
R = spec.park.reservoir
edge = R.edge


def swapped(key, a, b):
    ((new, w),) = R.update(key, a, b, R.exchange)
    assert w == 1
    return new


def donor_path(at, outer, avoid, donors):
    queue = deque([[outer]])
    seen = {outer, *avoid}
    while queue:
        p = queue.popleft()
        if p[-1] in donors:
            return list(reversed(p))
        for u in sorted(at(p[-1])):
            if u not in seen and len(p) < 24:
                queue.append(p + [u])
                seen.add(u)
    raise ValueError("No charge reserve within the bounded launch aperture")


def write_sequence(face, sites, at, donors):
    station, spare = next(
        (u, v)
        for u in face
        if u not in sites
        for v in sorted(at(u))
        if v not in sites and v not in face
    )
    turn = face.index(station)
    route = face[turn:] + face[:turn]
    tour = list(g.sides(route))
    # The donor can be lent to the otherwise neutral spare even where a
    # ready charged reserve was not present on the archival service book.
    path = donor_path(at, spare, set(), donors - {station})
    outward = list(zip(path, path[1:]))
    loan = outward + outward[-2::-1]
    write = tour + [(station, spare)] + tour[::-1] + [(station, spare)]
    return station, spare, loan + write + loan[::-1]


def write_winding(key, sequence, polarity):
    if not polarity:
        return key
    steps = sequence if polarity == 1 else sequence[::-1]
    for a, b in steps:
        key = swapped(key, a, b)
    return key


def field(faces, flux):
    edges = {edge(a, b) for face in faces for a, b in g.sides(face)}
    return g.ElectricField(
        edges, {pair: k for pair, k in flux.items() if pair in edges}, faces=faces
    )


def impulse(trace, mark, face):
    for a, b in g.sides(face):
        trace._put(a, b, trace.read(a, b) + mark)


def clock_marks(faces, tap, delayed):
    # Two successive, signed closed windings on the emitting face. The marked
    # receiver seam lies on the other face. Decode by its measured impulse response.
    def run(marks):
        ring = field(faces, {})
        out = []
        for k in range(9):
            if k in marks:
                impulse(ring, marks[k], faces[1])
            out.append(ring.read(*tap))
            ring.step(F(1, 3))
        return out

    impulse_trace = run({0: 1})
    lag = next(i for i, v in enumerate(impulse_trace) if v)
    writes = {0: 1, 4 + delayed: -1}
    seen = run(writes)
    known = []
    decoded = []
    for k in range(len(seen) - lag):
        rem = seen[k + lag] - sum(w * impulse_trace[k + lag - j] for j, w in known)
        code = F(rem) / F(impulse_trace[lag])
        if code:
            assert code in (1, -1)
            known.append((k, code))
            decoded.append([k + lag, int(code)])
    assert dict(known) == writes
    return decoded


def hand(rng, chip, duration):
    # Each port records the initial and final quadratures for its own two-gap hand.
    counts = rng.binomial(SHOTS, spec.port_readings(chip, duration))
    x, y = np.moveaxis(counts / SHOTS - 1 / 6, 2, 0)
    phase = np.arctan2(y, x)
    turn = (phase[1] - phase[0]) % (2 * np.pi)
    tol = 2 * asin(sqrt(2) * ERR / spec.GAIN)
    assert np.all(turn > tol) and np.all(turn + tol < np.pi)
    band = [max((turn - tol) / spec.GAPS), min((turn + tol) / spec.GAPS)]
    assert band[0] < duration < band[1]
    return dict(counts=counts.tolist(), duration_interval=[float(x) for x in band])


def bounds(p):
    return [floor((p - ERR) * 1e7) / 1e7, ceil((p + ERR) * 1e7) / 1e7]


def prob(t, delta):
    w = sqrt(1 + delta**2)
    return (sin(w * t / 2) / w) ** 2


def acquire(row, source, park, old, rng, chip):
    at = spec.st.services(row)
    dimer = tuple(old["dimer"])
    inner, outer = old["rail_from_inner_to_outer"]
    rail = edge(inner, outer)
    faces0 = [
        f for f in g.face_book(row, at, inner) if rail in {edge(*e) for e in g.sides(f)}
    ]
    assert len(faces0) == 1
    railface = faces0[0]
    emission = next(f for f in g.face_book(row, at, outer) if f != railface)
    faces = [railface, emission]
    shared = {edge(*e) for e in g.sides(railface)} & {
        edge(*e) for e in g.sides(emission)
    }
    assert len(shared) == 1
    # Receiver reads a different seam at the inner station. Face orientation
    # fixes its sign. Avoid the common seam and the moving tag's rail.
    tap = next(
        e for e in g.sides(railface) if inner in e and edge(*e) not in shared | {rail}
    )
    sign = 1 if (inner, outer) in g.sides(railface) else -1
    cycle = g.circulation(railface, sign)
    donor = donor_path(
        at,
        outer,
        {inner, *dimer, park["guard"]},
        source["charge_matched_reference"]["positive_charge_owners"],
    )
    schedule = spec.st.booking(source["roles"])
    waves = [
        R.opening(
            schedule,
            source["charge_matched_reference"]["positive_charge_owners"],
            at,
            s,
            dimer[1],
        )
        for s in product((0, 1), repeat=2)
    ]
    origins = set().union(*(w.keys() for w in waves))
    assert len(origins) == 64
    holds = set(map(tuple, park["controls"]["parked_bonds"])) | set(
        map(tuple, old["private_holds"])
    )
    holds |= {edge(x, v) for x in donor for v in at(x)}
    holds -= {rail, edge(*dimer)}
    permitted = set(source["charge_matched_reference"]["positive_charge_owners"]) - {
        donor[0]
    }
    writers = [write_sequence(f, {inner, outer, *dimer}, at, permitted) for f in faces]
    matrices = {}
    tap_steps = set()
    read_projectors = set()
    for k in sorted(origins):
        assert dict(k[0])[donor[0]] == 1 and dict(k[0]).get(outer, 4) == 4
        # Transpose the original red donor and the outer upper single. The
        # return stroke restores every intermediary. No new charge is inserted.
        travel = list(zip(donor, donor[1:]))
        tag = k
        for a, b in travel + travel[-2::-1]:
            tag = swapped(tag, a, b)
        assert dict(tag[0]).get(outer, 4) == 1 and dict(tag[0]).get(donor[0], 4) == 4
        assert {u: s for u, s in tag[0] if u not in {outer, donor[0]}} == {
            u: s for u, s in k[0] if u not in {outer, donor[0]}
        }
        # Both windings are made entirely of native enrolled swaps, including
        # the loan and return of the extra charge. All intermediate labels return.
        for f, (station, spare, seq) in zip(faces, writers, strict=True):
            plus = write_winding(tag, seq, 1)
            assert plus[0] == tag[0] and plus[2] == tag[2]
            assert write_winding(plus, seq, -1) == tag
            before, after = dict(tag[1]), dict(plus[1])
            assert {
                e: after.get(e, 0) - before.get(e, 0)
                for e in after.keys() | before.keys()
                if after.get(e, 0) != before.get(e, 0)
            } == dict(g.circulation(f))
        # With the charged donor resting off the rail, either source parity
        # has two upper singles here. Opening the exchange then writes no tag.
        assert swapped(k, inner, outer) == k
        for pilot in (-1, 0, 1):
            E = dict(tag[1])
            for e, v in cycle.items():
                E[e] = E.get(e, 0) + pilot * v
            held = write_winding(tag, writers[0][2], pilot * sign)
            assert held == R.seal(dict(tag[0]), E, tag[2])
            left = swapped(held, *dimer)
            basis = [
                swapped(left, inner, outer),
                left,
                swapped(held, inner, outer),
                held,
            ]
            # The later phase control writes and un-writes the same winding
            # coherently for either tag position, without inspecting the tag.
            for b in basis:
                plus = write_winding(b, writers[0][2], sign)
                assert plus[0] == b[0] and plus[2] == b[2]
                f0, f1 = dict(b[1]), dict(plus[1])
                assert {
                    e: f1.get(e, 0) - f0.get(e, 0)
                    for e in f1.keys() | f0.keys()
                    if f1.get(e, 0) != f0.get(e, 0)
                } == dict(cycle)
            bonds = spec.park.occupied_bonds(basis, at)
            H = probe.exact_column_block(basis, bonds, holds)
            # Same-load tag and medium keep both source-facing load terms.
            # Verify the entire generator, including all 64 fine openings.
            delta = H[0][0] - H[1][1]
            retained = [
                [H[i][j] - (H[3][3] if i == j else 0) for j in range(4)]
                for i in range(4)
            ]
            assert retained == [
                [delta, -F(1, 2), -F(1, 2), 0],
                [-F(1, 2), 0, 0, -F(1, 2)],
                [-F(1, 2), 0, delta, -F(1, 2)],
                [0, -F(1, 2), -F(1, 2), 0],
            ]
            assert matrices.setdefault(pilot, delta) == delta
            raw = [field(faces, dict(b[1])) for b in basis]
            assert raw[0].read(*tap) == raw[1].read(*tap)
            for f in raw:
                f.step(F(1, 3))
            readings = [f.read(*tap) - raw[1].read(*tap) for f in raw]
            tap_steps.add(readings[0])
            read_projectors.add(tuple(int(v != 0) for v in readings))
            assert readings == [readings[0], 0, readings[0], 0]
    assert len(tap_steps) == 1 and abs(next(iter(tap_steps))) == F(1, 9)
    assert len(read_projectors) == 1
    assert matrices[1] - matrices[0] == matrices[0] - matrices[-1] == 1
    # An actual source parity is an eigenstate before and throughout this run.
    # Probe endpoint probability is calculated using the independently evolving
    # four-level native matrix, and predicted with the isolated two-level formula.
    send_tap = next(
        e for e in g.sides(emission) if outer in e and edge(*e) not in shared
    )
    sent = clock_marks(faces, send_tap, 0)
    opt = clock_marks(faces, tap, 0)
    assert sent == [[0, 1], [4, -1]] and opt == [[1, 1], [5, -1]]
    assert (
        opt[1][0] - opt[0][0] == 4 and clock_marks(faces, tap, 1)[1][0] - opt[1][0] == 1
    )
    # The emitting and receiving stations date the identified marks using
    # their respective port hands on matched copies. The nominated exposure
    # per curl update is T/4. An altered gain tests the rate resolution.
    timed = {
        k: hand(rng, chip, T * (1.03 if k == "altered_gain" else 1))
        for k in (
            "even_inner",
            "even_outer",
            "odd_inner",
            "odd_outer",
            "release",
            "altered_gain",
        )
    }

    def ratio(a, b):
        first, last = timed[a]["duration_interval"], timed[b]["duration_interval"]
        return [first[0] / last[1], first[1] / last[0]]

    z = {k: ratio(k + "_inner", k + "_outer") for k in ("even", "odd")}
    z["altered_gain"] = ratio("altered_gain", "even_outer")
    assert all(v[0] <= 1 <= v[1] for k, v in z.items() if k != "altered_gain")
    assert z["altered_gain"][0] > max(z["even"][1], z["odd"][1])
    panels = {}
    for pilot, delta in sorted(matrices.items()):
        h = np.array(
            [
                [delta, -0.5, -0.5, 0],
                [-0.5, 0, 0, -0.5],
                [-0.5, 0, delta, -0.5],
                [0, -0.5, -0.5, 0],
            ],
            float,
        )
        u = expm(-1j * T * h)
        interval = timed["release"]["duration_interval"]
        w = sqrt(1 + float(delta) ** 2)
        assert w * interval[1] < np.pi
        forecast = [prob(t, float(delta)) for t in interval]
        cases = {}
        for s, label in [(1, "even"), (-1, "odd")]:
            v = u @ np.array([0, 1, 0, s]) / sqrt(2)
            p = float(abs(v[0]) ** 2 + abs(v[2]) ** 2)
            # A fresh stock analysis and a separate seam analysis each
            # resolve the sharp branches without a mid-flight inspection.
            read_probability = sum(
                abs(vv) ** 2 * flag
                for vv, flag in zip(v, next(iter(read_projectors)), strict=True)
            )
            assert abs(p - read_probability) < 1e-14
            shots = rng.binomial(SHOTS, [p, read_probability]).tolist()
            intervals = [bounds(n / SHOTS) for n in shots]
            assert all(b[0] <= forecast[1] and b[1] >= forecast[0] for b in intervals)
            cases[label] = dict(
                stock_hits=shots[0], electric_hits=shots[1], intervals=intervals
            )
        panels[str(pilot)] = dict(
            detuning=str(delta), predicted=forecast, source_parities=cases
        )
    positive = panels["1"]["source_parities"]["even"]["intervals"][1]
    negative = panels["-1"]["source_parities"]["even"]["intervals"][1]
    assert negative[0] > positive[1] or positive[0] > negative[1]
    # On matched copies let the charged tag fly freely for T, then close the
    # rail exchange for the same phase dwell pi. Its full measured detunings
    # when parked are unchanged: removing the live swap diagonal subtracts
    # the same 1/2 at both positions. Winding 0 or +1 adds a relative pi
    # between the two controls. Undo each winding before the joint reading.
    h0 = np.array([[float(matrices[0]), -0.5], [-0.5, 0]])
    psi = expm(-1j * T * h0) @ np.array([0, 1])
    phase_controls = {}
    for f in (0, 1):
        v = psi * np.exp(-1j * np.pi * np.array([float(matrices[f]), 0]))
        loc = float(abs(v[0]) ** 2)
        # The native quarter-turn analyser swaps the charge together with
        # its pointer. Its + and − settings read the incoming coherence.
        plus = expm(1j * np.pi * np.array([[0, 1], [1, 0]]) / 4) @ v
        minus = expm(-1j * np.pi * np.array([[0, 1], [1, 0]]) / 4) @ v
        counts = rng.binomial(SHOTS, [abs(plus[0]) ** 2, abs(minus[0]) ** 2]).tolist()
        current = float((abs(plus[0]) ** 2 - abs(minus[0]) ** 2) / 2)
        assert abs(current + np.imag(v[0].conjugate() * v[1])) < 1e-14
        measured = (counts[0] - counts[1]) / (2 * SHOTS)
        phase_controls[str(f)] = dict(
            winding=f,
            endpoint_probability=loc,
            expected_inward_current=current,
            quarter_turn_hits=counts,
            measured_current_interval=bounds(measured),
        )
    a, b = phase_controls.values()
    assert abs(a["endpoint_probability"] - b["endpoint_probability"]) < 1e-14
    assert abs(a["expected_inward_current"] + b["expected_inward_current"]) < 1e-14
    assert min(a["measured_current_interval"]) * max(
        b["measured_current_interval"]
    ) < 0 and all(
        z[0] * z[1] > 0
        for z in [a["measured_current_interval"], b["measured_current_interval"]]
    )
    return dict(
        dimer=dimer,
        guide=[inner, outer],
        donor_transposition=donor,
        optical_faces=faces,
        private_inner_tap=tap,
        protected_windings=[
            dict(writer=u, spare=v, swaps_including_loan=len(seq))
            for u, v, seq in writers
        ],
        recorded_fine_openings=len(origins),
        electric_step_at_remote_tap=str(next(iter(tap_steps))),
        private_outer_tap=send_tap,
        outer_signed_marks=sent,
        receiver_signed_marks=opt,
        delayed_second_mark=clock_marks(faces, tap, 1),
        local_phase_counts=timed,
        inner_over_outer_stationary_interval=z,
        matched_pilots=panels,
        opposite_current_controls=phase_controls,
    )


def compact_reader(raw, rows):
    @cache
    def read(u):
        peers, record = raw(u)
        rows[u] = [
            u,
            *peers,
            int(record[7]),
            *unpack_from("<3H", record, 8),
            int(record[47]),
        ]
        return peers, record

    return read


def deposited_reader(sample):
    rows = {r[0]: r[1:] for r in sample}
    assert len(rows) == len(sample)

    @cache
    def read(u):
        a, b, c, vote, r, s, t, complete = rows[u]
        record = bytearray(48)
        record[7], record[47] = vote, complete
        pack_into("<3H", record, 8, r, s, t)
        return (a, b, c), record

    return read


def run(archive, write):
    p = spec.pinned(spec.HERE.parent / "park.json", spec.PARK_SHA)
    tr = spec.pinned(spec.INPUT / "sphere-transfer.json", spec.TRANSFER_SHA)
    raw = RAILS.read_bytes()
    previous = json.loads(raw)
    assert previous["manifests"] == p["manifests"]
    rng = np.random.default_rng(26075101)
    chip = spec.hand_chip()
    panels = {}
    sample_path = HERE / "materials.json"
    saved = json.loads(sample_path.read_bytes()) if archive is None else None
    if saved is not None:
        assert (
            saved["manifests_sha256"] == p["manifests"]
            and saved["release"] == p["release"]
        )
    captures = {}
    for name in p["manifests"]:
        group = "level2" if name == "level2" else "level202"
        here = {}
        if archive is not None:
            native = (
                spec.st.small_rows(archive, name)[1]
                if group == "level2"
                else spec.st.mounted_rows(archive, int(name.split("-r")[1]))
            )
            row = compact_reader(native, here)
        else:
            row = deposited_reader(saved["sampled"][group])
        if name == "level2":
            source = next(
                x
                for x in tr["small_spheres"][name]["sources"]
                if x["roles"][2] == p["panels"][name]["guard"]
            )
        else:
            source = tr["level202"]
        panels[name] = acquire(
            row,
            source,
            p["panels"][name if name == "level2" else "level202-r3000"],
            previous["panels"][name]["apparatus"],
            rng,
            chip,
        )
        if archive is not None:
            rows = [here[u] for u in sorted(here)]
            assert captures.setdefault(group, rows) == rows
    if archive is not None:
        sample = dict(
            release=p["release"],
            manifests_sha256=p["manifests"],
            columns=[
                "owner",
                "peer0",
                "peer1",
                "peer2",
                "vote_bits",
                "rank0",
                "rank1",
                "rank2",
                "complete",
            ],
            sampled=captures,
        )
        compact = json.dumps(sample, separators=(",", ":")) + "\n"
        if write:
            sample_path.write_text(compact)
        elif sample_path.read_text() != compact:
            raise SystemExit("Mounted cuts differ from deposited material")
    return dict(
        release=p["release"],
        manifests_sha256=p["manifests"],
        parent_rail_sha256=sha256(raw).hexdigest(),
        material_sha256=sha256(sample_path.read_bytes()).hexdigest(),
        shots_per_bank=SHOTS,
        simultaneous_coverage=0.99,
        panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive",
        type=Path,
        help="reacquire from the pinned original release instead of the compact material deposit",
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable verification assertions")
    payload = json.dumps(run(args.archive, args.write), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(payload)
    elif path.read_text() != payload:
        raise SystemExit("Charged-guide result changed")
    print(
        "Verified charged guide, separate electric readout, source parity and clock controls."
    )
