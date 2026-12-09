"""Two archive-mounted equal-charge material hands time a tagged electrical transmission."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, ceil, floor, log, sin, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_26.tagged_mass_response.released_source import release
from . import measure as six


HERE = Path(__file__).resolve().parent
MOUNTS = ((53, 61), (203, 202))
LAUNCH = (53, 42)
READ = (203, 200)
EMIT = (1, 5, 9)
CASES = ("plus", "minus", "receiver_fast", "late_middle")
SHOTS = 2**22


def acquire_apparatus(root, chart):
    folder = root / chart["release"] / "observations" / chart["run"]
    raw = (folder / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == chart["manifest_sha256"]
    size = json.loads(raw)["owners"]

    def mapped(name, dtype, width):
        return np.memmap(
            folder / "material" / name, dtype=dtype, mode="r", shape=(size, width)
        )

    peers = mapped("neighbors.u32", "<u4", 3)
    reverse = mapped("reverse.u8", "u1", 3)
    rows = mapped("rows.u8", "u1", 48)
    electric = mapped("electric.i8", "i1", 8)
    keys = mapped("keys.u64", "<u8", 1)
    core = mapped("core-mask.u8", "u1", 1)
    result = []
    for a, b in MOUNTS:
        slot = peers[a].tolist().index(b)
        back = int(reverse[a, slot])
        assert (int(peers[b, back]), int(reverse[b, back])) == (a, slot)
        assert rows[a, 4 + slot] >> 4 != 3 and rows[b, 4 + back] >> 4 != 3
        assert electric[a, slot] == -electric[b, back] and electric[a, slot] != -128
        result.append(
            dict(
                owners=[a, b],
                keys=[int(keys[i, 0]) for i in (a, b)],
                loads=[int(rows[i, 1]) for i in (a, b)],
                charges=[int(electric[i, 6]) for i in (a, b)],
                slots=[slot, back],
                port_bytes=[int(rows[a, 4 + slot]), int(rows[b, 4 + back])],
                initial_flux=int(electric[a, slot]),
            )
        )
    start = (203, peers[203].tolist().index(202))
    u, slot = start
    face, seams = [], {}
    while u not in face:
        face.append(u)
        v, back = int(peers[u, slot]), int(reverse[u, slot])
        assert core[u, 0] and core[v, 0] and len(face) <= 6
        assert (int(peers[v, back]), int(reverse[v, back])) == (u, slot)
        assert rows[u, 4 + slot] >> 4 != 3 and rows[v, 4 + back] >> 4 != 3
        value = int(electric[u, slot])
        assert value != -128 and value == -int(electric[v, back])
        seams[tuple(sorted((u, v)))] = value if u < v else -value
        u, slot = v, (back + 1) % 3
    assert (u, slot) == start and face == [203, 202, 205, 207, 206, 201]
    pilot = [205, 207]
    return dict(
        mounts=result,
        face=face,
        seams=[[a, b, v] for (a, b), v in sorted(seams.items())],
        pilot_owners=pilot,
        pilot_loads=[int(rows[u, 1]) for u in pilot],
        pilot_charges=[int(electric[u, 6]) for u in pilot],
    )


def extra_face(chart, apparatus):
    flux = {(a, b): v for a, b, v in chart["electric"]}
    for a, b, v in apparatus["seams"]:
        assert flux.get((a, b), v) == v
        flux[a, b] = v
    return dict(
        chart,
        faces=chart["faces"] + [apparatus["face"]],
        electric=[[a, b, v] for (a, b), v in sorted(flux.items())],
    )


def local_bearing(chart, apparatus):
    # Two private taps read the two face currents at 203; the clock lives on their shared chord.
    taps = [(203, 200), (203, 201)]

    def incidence(faces):
        return sp.Matrix(
            [
                [
                    int((a, b) in list(zip(face, face[1:] + face[:1])))
                    - int((b, a) in list(zip(face, face[1:] + face[:1])))
                    for face in faces
                ]
                for a, b in taps
            ]
        )

    assert (
        incidence(chart["faces"][:-1]).rank() == 1
        and incidence(chart["faces"]).rank() == 2
    )
    flux = {(a, b): v for a, b, v in chart["electric"]}

    def trajectory(edge, stock, steps):
        ref = ElectricField(flux, flux, faces=chart["faces"])
        marked = ElectricField(flux, flux, faces=chart["faces"])
        marked.apply_term(*edge, swap_term(*stock, marked.read(*edge)))
        out = []
        for k in range(steps):
            marked.step()
            ref.step()
            if k == 0:
                marked.apply_term(
                    *edge, swap_term(*reversed(stock), marked.read(*edge))
                )
            out.append([marked.read(*t) - ref.read(*t) for t in taps])
        return out

    assert apparatus["pilot_loads"] == [1, 0] and apparatus["pilot_charges"] == [1, 0]
    first = trajectory((248, 251), (1, 4), 1)[0]
    second = trajectory(tuple(apparatus["pilot_owners"]), (1, 0), 1)[0]
    assert sp.Matrix([first, second]).det() != 0
    ray = trajectory(LAUNCH, (0, 5), 5)
    assert ray[2][0] and ray[2][1] == 0 and ray[3][1]

    def pairs(vals):
        return [[str(a), str(b)] for a, b in vals]

    return dict(
        ranks_before_after=[1, 2],
        taps=taps,
        calibration_first_pairs=pairs([first, second]),
        transmitter_pairs=pairs(ray),
    )


def check_clock_actions(mounts):
    label = {(0, 0): 0, (1, 0): 4, (1, -3): 5, (2, -3): 6}
    flux = sp.Symbol("F", real=True)
    swap = sp.Matrix([[0, 1], [1, 0]])
    for row in mounts:
        left, right = [
            label[entry] for entry in zip(row["loads"], row["charges"], strict=True)
        ]
        assert left != right and CHARGE_THIRDS[left] == CHARGE_THIRDS[right]
        for a, b in ((left, right), (right, left)):
            moved = swap_term(a, b, flux)
            assert (moved.left, moved.right, moved.flux, moved.amplitude) == (
                b,
                a,
                flux,
                1,
            )
        identity = sp.eye(2)
        common = (row["loads"][0] - row["loads"][1]) ** 2 + flux**2 / 18
        h = common * identity + (identity - swap) / 2
        assert h - sp.trace(h) * identity / 2 == -swap / 2

    # During the first swap the sender's coherent stock can reside at 42.
    # Both words produce the same field displacement, with exact restoration.
    for stock in (0, 4):
        out = swap_term(stock, 5, flux)
        assert out.flux == flux - 3 and out.amplitude == 1
        after_drift = sp.Symbol("Fnew")
        home = swap_term(out.left, out.right, after_drift)
        assert (home.left, home.right, home.flux) == (stock, 5, after_drift + 3)


def field_record(chart, flux, drop, late):
    field = ElectricField(flux, flux, faces=chart["faces"])
    trace = []
    for i in range(14):
        trace.append((field.read(*READ), field.read(203, 201)))
        mark = i in EMIT and i != drop
        if mark:
            field.apply_term(*LAUNCH, swap_term(0, 5, field.read(*LAUNCH)))
        if not (late and i == 6):
            field.step()
        if mark:
            field.apply_term(*LAUNCH, swap_term(5, 0, field.read(*LAUNCH)))
    return trace


def clock_stamps(chart, archive, late):
    folder = (
        None
        if archive is None
        else archive / chart["release"] / "observations" / chart["run"]
    )
    nodes, edges, _ = release.archive(folder)
    words, _, _, _ = release.chamber(edges)
    assert set(nodes).isdisjoint((*MOUNTS[0], *MOUNTS[1], *LAUNCH, *READ))
    arrivals = []
    same_word_trace = {}
    for _, values in words:
        flux = {(a, b): v for a, b, v in chart["electric"]}
        for (u, v), f in zip(edges, values, strict=True):
            a, b = nodes[u], nodes[v]
            flux[tuple(sorted((a, b)))] = int(f) if a < b else -int(f)
        trace = field_record(chart, flux, None, late)
        one = []
        for emit in EMIT:
            ref = field_record(chart, flux, emit, late)
            response = [
                tuple(a - b for a, b in zip(signal, blank, strict=True))
                for signal, blank in zip(trace, ref, strict=True)
            ]
            if emit in same_word_trace:
                assert response == same_word_trace[emit]
            else:
                same_word_trace[emit] = response
            k = next(i for i, pair in enumerate(response) if pair != (0, 0))
            one.append((k, str(response[k][0])))
            assert response[k][1] == 0
        if arrivals:
            assert arrivals == one
        arrivals = one
    expected = [4, 9 if late else 8, 12]
    assert [a for a, _ in arrivals] == expected and len(words) == 30
    return arrivals


def enclose(a, b):
    return [floor(a * 10**8) / 10**8, ceil(b * 10**8) / 10**8]


def phase_count(action, rng, radius):
    # Independent acquisition by exact diagonalization of the odd exchange projector.
    h = np.array([[0.5, -0.5], [-0.5, 0.5]])
    eigenvalues, vectors = np.linalg.eigh(h)
    evolution = (vectors * np.exp(-1j * eigenvalues * float(action))) @ vectors.T
    p = abs(evolution[1, 0]) ** 2
    assert abs(p - sin(float(action) / 2) ** 2) < 1e-13
    changed = int(rng.binomial(SHOTS, p))
    a, b = changed / SHOTS - radius, changed / SHOTS + radius
    assert 0 < a < b < 1
    return changed, enclose(2 * asin(sqrt(a)), 2 * asin(sqrt(b)))


def spacing(phases):
    return [
        enclose(right[0] - left[1], right[1] - left[0])
        for left, right in zip(phases[:-1], phases[1:])
    ]


def ratios(a, b):
    return [enclose(s[0] / r[1], s[1] / r[0]) for s, r in zip(a, b, strict=True)]


def run(archive, apparatus):
    chart = json.loads((six.HERE / "source.json").read_text())
    if archive is not None:
        assert (
            six.archive_fixture(archive) == chart
            and acquire_apparatus(archive, chart) == apparatus
        )
    check_clock_actions(apparatus["mounts"])
    chart = extra_face(chart, apparatus)
    bearing = local_bearing(chart, apparatus)
    joined = json.loads((HERE / "matched-pilot.json").read_text())
    assert joined["manifest_sha256"] == chart["manifest_sha256"]
    normal, paused = (clock_stamps(chart, archive, late) for late in (False, True))
    rng = np.random.default_rng(5320320261209)
    radius = sqrt(log(2 * len(CASES) * 6 / 0.01) / (2 * SHOTS)) + 1e-12
    result = {}
    for case in CASES:
        input_actions = [Q(3, 10) + Q(6, 25) * (e - j) for j, e in enumerate(EMIT)]
        received = paused if case == "late_middle" else normal
        speed = Q(9, 40) if case == "receiver_fast" else Q(9, 50)
        output_actions = [Q(1, 5) + k * speed for k, _ in received]
        counts, phases = {}, {}
        for hand, actions in (("53", input_actions), ("203", output_actions)):
            observations = [phase_count(a, rng, radius) for a in actions]
            counts[hand] = [x[0] for x in observations]
            phases[hand] = [x[1] for x in observations]
        frequency = ratios(spacing(phases["53"]), spacing(phases["203"]))
        targets = {
            "plus": [Q(1), Q(1)],
            "minus": [Q(1), Q(1)],
            "receiver_fast": [Q(4, 5)] * 2,
            "late_middle": [Q(4, 5), Q(4, 3)],
        }[case]
        for (a, b), want in zip(frequency, targets, strict=True):
            assert a <= want <= b
            if want != 1:
                assert not a <= 1 <= b
        result[case] = dict(
            counts=counts,
            local_phase_intervals=phases,
            received_over_emitted_frequency=frequency,
            predicted=list(map(str, targets)),
        )
    return dict(
        release=chart["release"],
        run=chart["run"],
        manifest_sha256=chart["manifest_sha256"],
        apparatus=apparatus,
        native_direction=bearing,
        normal_arrival_and_flux=normal,
        held_middle_and_flux=paused,
        copies_per_count=SHOTS,
        simultaneous_coverage=0.99,
        cases=result,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "material-hands.json"
    chart = json.loads((six.HERE / "source.json").read_text())
    apparatus = (
        acquire_apparatus(args.archive, chart)
        if args.archive
        else json.loads(path.read_text())["apparatus"]
    )
    result = run(args.archive, apparatus)
    raw = json.dumps(result, indent=2) + "\n"
    if args.write:
        path.write_text(raw)
    else:
        assert json.loads(raw) == json.loads(path.read_text())
        print(
            "Verified both material hands, thirty source words, three signal marks and both controls."
        )
