"""Independent review using Pauli eigenspinors, terminal counts and an entangled spectator."""

import cmath
import gzip
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
BANKS = 131072


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def angular_bin(values, radii):
    center = sum(cmath.phase(z) for z in values)
    half = 0.0
    for value, radius in zip(values, radii, strict=True):
        if abs(value) <= radius:
            return None
        error = math.asin(radius / abs(value))
        if abs(cmath.phase(value)) + error >= math.pi:
            return None
        half += error
    lo, hi = (
        math.ceil((center - half) / math.tau - 1e-11),
        math.floor((center + half) / math.tau + 1e-11),
    )
    return lo if lo == hi else None


def winding(packet, faces):
    variance = 2 * math.log(2 * BANKS / 0.01)
    spin = np.array(packet["spin"])
    totals = spin.sum(axis=-1)
    mean = (spin[:, :, 0] - spin[:, :, 2]) / totals
    norms = np.linalg.norm(mean, axis=-1)
    axis_err = 2 * np.sqrt(np.sum(variance / totals, axis=-1)) / norms
    axes = mean / norms[:, None]
    # Construct independent, gauge-arbitrary spinors from the measured Cartesian projections.
    _, vec = np.linalg.eigh(np.einsum("ij,jab->iab", axes, SIGMA))
    spinors = vec[:, :, -1]
    overlap = spinors.conj() @ spinors.T
    i, j, k = faces.T
    folded = overlap[i, j] * overlap[j, k] * overlap[k, i]
    derived_degree = angular_bin(
        folded, 0.75 * (axis_err[i] + axis_err[j] + axis_err[k]) + 1e-12
    )
    clicks = np.array(packet["cyclic"])
    m = (clicks[:, :, 0] - clicks[:, :, 1]) / clicks.sum(axis=-1)
    direct = m[:, 0] + 1j * m[:, 1]
    minus = np.array(packet["self_swap"])
    assert np.all(minus[:, 1] == 0)
    # Exact one-sided bound for no SWAP-minus counts, then allow the purity discrepancy.
    imperfection = -np.expm1(math.log(0.01 / BANKS) / minus.sum(axis=-1))
    observed = angular_bin(
        direct,
        np.sqrt((variance / clicks.sum(axis=-1)).sum(axis=-1))
        + 4 * (imperfection[i] + imperfection[j] + imperfection[k])
        + 1e-12,
    )
    # Independent check of the phase wrap from raw ray overlaps before midpoint interpolation.
    wrap = round(np.sum(2 * np.angle(folded) - np.angle(folded**2)) / math.tau)
    return observed, derived_degree, wrap


def direction_rows(packet):
    spin = np.array(packet)
    raw = (spin[:, :, 0] - spin[:, :, 2]) / spin.sum(axis=-1)
    return raw / np.linalg.norm(raw, axis=-1, keepdims=True)


def spinor_phase(triangles):
    _, vectors = np.linalg.eigh(np.einsum("...j,jab->...ab", triangles, SIGMA))
    v = vectors[..., -1]
    sides = (v.conj() * np.roll(v, -1, axis=1)).sum(axis=-1)
    return np.angle(np.prod(sides, axis=1))


def independent_midpoints(packet, faces):
    triangles = direction_rows(packet["spin"])[faces]
    for step in range(5):
        angles = spinor_phase(triangles)
        if max(abs(angles)) < math.pi / 2 - 1e-10:
            return step, round(sum(np.angle(np.exp(2j * angles))) / math.tau)
        a, b, c = triangles.transpose(1, 0, 2)

        def middle(x, y):
            total = x + y
            return total / np.linalg.norm(total, axis=-1, keepdims=True)

        u, v, w = middle(a, b), middle(b, c), middle(c, a)
        # Shared unoriented edges have the identical midpoint by commutativity of x+y.
        triangles = np.concatenate(
            [np.stack(t, axis=1) for t in ((a, u, w), (u, b, v), (w, v, c), (u, v, w))]
        )
    raise ValueError("unresolved midpoint panel")


def caps(data):
    checks = 0
    for p in data["packets"]:
        if "cap_spin" not in p:
            continue
        xyz = direction_rows(p["spin"] + p["cap_spin"])
        face_phases = spinor_phase(xyz[np.array(data["mesh"])])
        values = {
            key: round(sum(sign * face_phases[i] for i, sign in region) / math.tau)
            for key, region in data["regions"].items()
        }
        expect = 1 if p["visit"] == 0 else 0
        assert values == {
            "north": -int(p["visit"] == 90),
            "south": 0,
            "belt": int(p["visit"] in (0, 90)),
            "whole": expect,
        }
        checks += 1
    assert checks == 16


def charge():
    experiments = ROOT / "row_01/charge_closure"
    rows = {}
    for f, arm in (
        ("counts.json.gz", "native_plus"),
        ("retention_counts.json.gz", "fresh_full"),
    ):
        data = archive(experiments / f)
        faces = np.array(data["faces"])
        if arm == "fresh_full":
            caps(data)
        for p in data["packets"]:
            if p["arm"] == arm:
                if arm == "native_plus" and p["visit"] == 90:
                    assert independent_midpoints(p, faces) == (3, 2)
                rows[p["word"], p["station"], arm, p["visit"]] = winding(p, faces)
    cells = 0
    for w in (731011, 731012):
        for s in (910401, 910402):
            old = [rows[w, s, "native_plus", i] for i in range(91)]
            more = [rows[w, s, "fresh_full", i] for i in range(91)]
            assert [z[0] for z in old[35:38]] == [1, 0, 1]
            assert old[90] == more[0] == (1, 1, 1)
            assert 2 * old[90][1] == 2
            assert [i for i, z in enumerate(old) if z[1] != 1] == (
                list(range(22, 29)) if w == 731011 else []
            )
            assert all(z[1] in (0, 1) for z in old)
            assert sum(z[0] is None for z in old) == 11
            assert (
                next(i for i, z in enumerate(more) if z[0] not in (1, None)) == 3
                and more[3][0] == 0
            )
            assert more[2][0] == (None if w == 731011 else 1) and more[5][0] == 1
            assert (
                next(i for i, z in enumerate(more) if z[1] not in (1, None)) == 20
                and more[20][1] == 0
            )
            cells += len(old) + len(more)
    return cells


def challenge_spectator():
    # One- and zero-mark inputs rotate into *different* two-mark vectors.
    counts = np.add.outer([0] * 3 + [1] * 3, [0] * 3 + [1] * 3).ravel()
    numbers = [np.flatnonzero(counts == i) for i in range(3)]
    pair = np.eye(36)
    for left, right, angle in (
        (numbers[0][2], numbers[2][2], 0.13),
        (numbers[1][3], numbers[2][4], 0.27),
    ):
        c, s = math.cos(angle), math.sin(angle)
        pair[np.ix_([left, right], [left, right])] = [[c, -s], [s, c]]
    trace_bounds = []
    for n, block in enumerate(numbers[:2]):
        forbidden = pair[np.ix_(counts != n, block)]
        trace_bounds.append(np.linalg.norm(forbidden) ** 2)
    # Five levels of the independent spectator. Three carry 0 marks, two carry 1.
    outside = np.array([0, 0, 0, 1, 1])
    count_global = np.add.outer(counts, outside).ravel()
    beyond = np.kron(pair, np.eye(5))[np.ix_(count_global != 1, count_global == 1)]
    eigs = np.linalg.eigvalsh(beyond.conj().T @ beyond)
    assert abs(eigs[-1] - max(trace_bounds)) < 1e-13
    # Worst-case rate can attain the tracial factor. Repeated coherent error violates linear addition.
    one = math.sin(0.001) ** 2
    actual = math.sin(0.001 * 150) ** 2
    assert 150 * one < actual < 150**2 * one
    return float(eigs[-1]), actual


def rotation_bound():
    # Average two independent class characters. Symmetric/alternating parts use g².
    phi = (1 + math.sqrt(5)) / 2
    weights = np.array([1, 15, 20, 12, 12])
    first = np.array([3, -1, 0, phi, 1 - phi])
    second = np.array([3, -1, 0, 1 - phi, phi])
    square = second[[0, 0, 2, 4, 3]]
    mixed = first * second
    sym = (second**2 + square) / 2
    alt = (second**2 - square) / 2
    five = np.array([5, 1, -1, 0, 0])
    assert np.allclose(sym - 1, five) and np.allclose(alt, second)
    assert np.allclose(
        [np.dot(weights * mixed, r) / 60 for r in (np.ones(5), five, alt)], [0, 1, 0]
    )

    # For an unoriented seam its half-turn fixes an even/odd splitting inside each exchange parity.
    def restricted(character):
        dim, half_turn = character[:2]
        return np.array([(dim + half_turn) / 2, (dim - half_turn) / 2])

    assert np.array_equal(restricted(mixed), [5, 4])
    assert np.array_equal(restricted(sym), [4, 2])
    assert np.array_equal(restricted(alt), [1, 2])
    assert all(np.all(restricted(r) <= restricted(mixed)) for r in (sym, alt))
    return 5 / 18, float((sum(restricted(sym)) + sum(restricted(alt))) / 18)


def observers():
    d = archive(ROOT / "row_04/orbital_line/records.json.gz")
    seen = start = late = away = 0
    for lab in d["labs"]:
        stop = lab["stops"]["150"]
        start += sum(
            n
            for idx, n in enumerate(stop["all_original_words"])
            if idx.bit_count() == 1
        )
        for label in ("native", "quarter_exchange", "sector_loss", "equalized_reader"):
            a = stop["arms"][label]
            matrix = np.array(a["single_observer_verdict"])
            panel = np.array(a["joint_panel_weight"])
            assert np.sum(a["local_disagreements_on_jointly_read_sites"]) == 0
            if label == "native":
                seen += np.trace(matrix[:, :12])
                late += matrix[:, 13].sum()
                assert panel[1, 1] == matrix[:, :12].sum()
            elif label == "quarter_exchange":
                away += matrix[:, :12].sum() - np.trace(matrix[:, :12])
            else:
                assert matrix[:, :12].sum() == 0
    assert (seen, start, late, away) == (735, 749, 14, 676)
    return starts_text(seen, start, late, away)


def starts_text(seen, start, late, away):
    return f"{seen}/{start} agreed, {late} deadlines, {away} exchanges moved"


if __name__ == "__main__":
    print(
        f"{charge()} station/word/time readings on the original and fully connected continuation."
    )
    print("Spectator and unmonitored coherent loss:", challenge_spectator())
    print("Global and seam-family tracial maxima:", rotation_bound())
    print(observers())
