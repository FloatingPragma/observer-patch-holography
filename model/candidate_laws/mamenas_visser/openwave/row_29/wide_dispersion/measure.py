"""Read wavelength and time on matched level-202 Mamenas–Visser loops."""

import argparse
from collections import deque
from functools import cache
import gzip
from hashlib import sha256
import json
from math import acos, asin, cos, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.field.instrument import (
    ring,
)
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import X

HERE = Path(__file__).resolve().parent
TAPE = HERE.parents[1] / "row_11" / "long_slice" / "wide_trajectory.npz"
LENGTHS = (5, 8, 12)
TIMES = (1, 2, 3, 5, 8)
WINDINGS = (0, 1, 2)
SEEDS = (2026290201, 2026290227)
SHOTS, FAMILY = 2**28, 2**18
RADIUS = sqrt(2 * log(2 * FAMILY / 0.01) / SHOTS)
GAP = 0.23
NB = tuple(
    sorted(q if p == a else p for p, q in law.LABELLING if a in (p, q))
    for a in range(12)
)


@cache
def loops(word, n):
    cleared = {p for p in range(12) if not (int(word) >> p) & 1}
    if n == 5:
        return min(
            (tuple(ring(p)) for p in range(12) if set(ring(p)) <= cleared), default=None
        )

    def visit(path):
        if len(path) == n:
            if path[0] in NB[path[-1]] and path[1] < path[-1]:
                yield path
            return
        for v in NB[path[-1]]:
            if v > path[0] and v in cleared and v not in path:
                yield from visit((*path, v))

    return next((path for start in sorted(cleared) for path in visit((start,))), None)


def native_geometry(cfg, geometry, owners, words, masks):
    indexes = {owner: i for i, owner in enumerate(owners)}
    live = {
        (owner, p): {(owner, q) for q in NB[p] if not (int(words[i]) >> q) & 1}
        for i, owner in enumerate(owners)
        for p in range(12)
        if not (int(words[i]) >> p) & 1
    }
    exterior = []
    for i, owner in enumerate(owners):
        for slot, p in enumerate(geometry(owner)):
            other, back = peer(cfg, 202, owner, slot)
            if other not in indexes or other <= owner:
                continue
            q = geometry(other)[back]
            x, y = (owner, p), (other, q)
            if x not in live or y not in live:
                continue
            np.testing.assert_array_equal(
                masks[:, i, 30 + slot], masks[:, indexes[other], 30 + back]
            )
            live[x].add(y)
            live[y].add(x)
            exterior.append((x, y))
    lengths = []
    for source, target in exterior:
        queue = deque([(source, 0)])
        seen = {source}
        while queue:
            at, d = queue.popleft()
            if at == target:
                lengths.append(d + 1)
                break
            for after in live[at]:
                if (at, after) == (source, target) or after in seen:
                    continue
                seen.add(after)
                queue.append((after, d + 1))
    return {
        "sector_zero_ports": len(live),
        "sector_zero_gateways": len(exterior),
        "shortest_cycle_lengths_for_gateways_on_loops": sorted(lengths),
    }


def stock_word(cfg, geometry, owner, port, masks, clickwords):
    gate = None
    if port in geometry(owner):
        slot = geometry(owner).index(port)
        other, back = peer(cfg, 202, owner, slot)
        q = geometry(other)[back]
        gate = (30 + slot, (port, q) if owner < other else (q, port))
    stock, word = X.astype(complex), np.eye(3, dtype=complex)
    for sweep, row in enumerate(masks):
        order = range(30) if sweep % 2 == 0 else reversed(range(30))
        incident = [(i, law.LABELLING[i]) for i in order if port in law.LABELLING[i]]
        if gate is not None:
            incident.append(gate)
        for i, pair in incident:
            turn = sim.rotation(*pair, int(row[i]).bit_count())
            stock = turn @ stock
            if sweep >= len(masks) - 2:
                word = turn[:3, :3] @ word
    np.testing.assert_allclose(np.vdot(stock, stock), 1, atol=2e-12, rtol=0)
    variates = sim.wide_draws(202)(47, sim.READER, 0, (owner,), 24).reshape(2, 12)[
        :, port
    ]
    np.testing.assert_array_equal(
        variates < 1 - abs(stock[0]) ** 2, (clickwords[-1] >> port) & 1
    )
    values, rays = np.linalg.eig(word)
    positive = values[np.argmax(values.imag)]
    if positive.imag < 2e-12:
        raise ValueError("The held word does not resolve the local rotation axis")
    phases = np.array([positive, positive.conjugate()])
    # Basis completeness and the local vacuum ray are independent of winding.
    np.testing.assert_allclose(
        sorted(values.real), sorted([*phases.real, 1.0]), atol=2e-12, rtol=0
    )
    np.testing.assert_allclose(rays.conj().T @ rays, np.eye(3), atol=2e-12, rtol=0)
    return phases / abs(positive)


class Station:
    def __init__(self, seed):
        self.rng = np.random.default_rng(seed)
        self.bins = 0

    def read(self, p):
        p = np.asarray(p, dtype=float)
        if np.min(p) < -1e-12 or abs(p.sum() - 1) > 1e-12:
            raise ValueError("Incomplete detector menu")
        p = np.maximum(p, 0)
        self.bins += len(p)
        return self.rng.multinomial(SHOTS, p / p.sum()).tolist()

    def quadrature(self, z, outside=0.0):
        return [
            self.read([(1 - outside + q) / 2, (1 - outside - q) / 2, outside])
            for q in (z.real, z.imag)
        ]


def decode(rows):
    return complex(*[(a - b) / SHOTS for a, b, _ in rows])


def signed(rows):
    return complex(*[(pp - pm - mp + mm) / SHOTS for pp, pm, mp, mm in rows])


def magnitude(z, radius):
    return [max(0.0, abs(z) - radius), abs(z) + radius]


def phase_bounds(z, error):
    if abs(z) <= error:
        return None
    v, r = float(np.angle(z)), asin(error / abs(z))
    return [v - r, v + r]


def spatial(station, wave):
    gradients = 2 * wave.conj() * np.roll(wave, -1)
    counts = [
        [
            station.read([(1 + q) / 4, (1 - q) / 4, (1 - q) / 4, (1 + q) / 4])
            for q in (z.real, z.imag)
        ]
        for z in gradients
    ]
    z = sum(signed(row) for row in counts) / 2
    return {
        "neighbor_pair_sign_counts": counts,
        "wavenumber_99_radians_per_seam": phase_bounds(z, len(wave) * RADIUS / sqrt(2)),
    }


def guide(turns, phase, gap):
    n = len(turns)
    compensator = np.exp(-1j * phase[:, None] * np.array([1, -1]))
    coin = np.array(
        [[np.cos(gap), -1j * np.sin(gap)], [-1j * np.sin(gap), np.cos(gap)]]
    )
    shift = np.zeros((2 * n, 2 * n))
    for j in range(n):
        for s, direction in enumerate((1, -1)):
            shift[2 * ((j + direction) % n) + s, j * 2 + s] = 1
    return shift @ np.kron(np.eye(n), coin) @ np.diag((turns * compensator).ravel())


def temporal(station, matrix, wave, spin):
    n = len(wave)
    source = np.zeros((n, 2), dtype=complex)
    source[:, spin] = wave
    frame = wave.conj() * sqrt(n)
    counts = {}
    for t in TIMES:
        evolved = (np.linalg.matrix_power(matrix, t) @ source.ravel()).reshape(n, 2)
        counts[str(t)] = [
            station.quadrature(z * u, abs(other) ** 2 / 2)
            for z, u, other in zip(
                evolved[:, spin], frame, evolved[:, 1 - spin], strict=True
            )
        ]
    return counts


def decode_panel(counts, phases=None, spin=0, uncertainty=None):
    panel = {}
    for t, rows in counts.items():
        z = np.array([decode(row) for row in rows])
        n = len(z)
        t = int(t)
        r = sqrt(2 * n) * RADIUS
        if phases is not None:
            r += np.dot(np.abs(z) + sqrt(2) * RADIUS, uncertainty) * t / sqrt(n)
            z *= np.exp((-1j if spin == 0 else 1j) * t * phases)
        panel[t] = (z.sum() / sqrt(n), r)
    return panel


def analyze(panel):
    zero = panel[0]
    xyz = [zero[i] for i in (1, 2, 3)]
    z = xyz[2][0] - 2 * xyz[1][0] + xyz[0][0]
    r = xyz[2][1] + 2 * xyz[1][1] + xyz[0][1]
    return {
        "zero_mode_curvature_99": magnitude(z, r),
        "winding_1_vs_0_one_word_99": magnitude(
            panel[1][1][0] - xyz[0][0], panel[1][1][1] + xyz[0][1]
        ),
        "winding_2_vs_0_one_word_99": magnitude(
            panel[2][1][0] - xyz[0][0], panel[2][1][1] + xyz[0][1]
        ),
        "return_quadratures_and_radius": {
            str(k): {str(t): [z.real, z.imag, r] for t, (z, r) in p.items()}
            for k, p in panel.items()
        },
    }


def clock_frequency(a, b):
    mean = (a[0].real + b[0].real) / 2
    err = (a[1] + b[1]) / 2
    return [acos(min(1, mean + err)), acos(max(-1, mean - err))]


def measure_loop(station, turns):
    n = len(turns)
    phase_counts = [station.quadrature(p) for p in turns[:, 0]]
    clocks = np.array([decode(rows) for rows in phase_counts])
    angles = np.angle(clocks)
    uncertainty = np.arcsin(sqrt(2) * RADIUS / abs(clocks))
    assert np.all(np.abs(np.angle(turns[:, 0] * np.exp(-1j * angles))) <= uncertainty)
    matrices = {
        "native": np.diag(turns.ravel()),
        "supplied_gapless": guide(turns, angles, 0.0),
        "supplied_gapped": guide(turns, angles, GAP),
    }
    waves = {k: np.exp(2j * np.pi * k * np.arange(n) / n) / sqrt(n) for k in WINDINGS}
    spatial_records = {str(k): spatial(station, wave) for k, wave in waves.items()}
    for k in WINDINGS:
        lo, hi = spatial_records[str(k)]["wavenumber_99_radians_per_seam"]
        assert lo <= 2 * np.pi * k / n <= hi
    arms = {}
    for name, matrix in matrices.items():
        records, panels = [], []
        for spin in (0, 1):
            rows = {
                k: temporal(station, matrix, wave, spin) for k, wave in waves.items()
            }
            panel = {k: decode_panel(row) for k, row in rows.items()}
            local = (abs(matrix[:, spin]) ** 2).reshape(n, 2)
            pulse = station.read(local.ravel())
            records.append(
                {
                    "temporal_counts": rows,
                    "derived": analyze(panel),
                    "localized_pulse_site_and_sign": pulse,
                }
            )
            panels.append(panel)
            if name == "native":
                compensated = {
                    k: decode_panel(row, angles, spin, uncertainty)
                    for k, row in rows.items()
                }
                assert pulse[spin] == SHOTS
                for by_time in panel.values():
                    for t, (z, radius) in by_time.items():
                        assert abs(z - np.mean(turns[:, spin] ** t)) <= radius
                for by_time in compensated.values():
                    assert all(abs(z - 1) <= radius for z, radius in by_time.values())
                records[-1]["local_clock_demodulated"] = analyze(compensated)
            elif name == "supplied_gapless":
                direction = 1 if spin == 0 else n - 1
                assert pulse[2 * direction + spin] == SHOTS
        freq = (
            [clock_frequency(panels[0][k][1], panels[1][k][1]) for k in WINDINGS]
            if name != "native"
            else None
        )
        if freq is not None:
            gap = GAP if name == "supplied_gapped" else 0
            phase_error = max(uncertainty)
            for k in WINDINGS:
                omega = acos(cos(gap) * cos(2 * np.pi * k / n))
                for t in TIMES:
                    a, ra = panels[0][k][t]
                    b, rb = panels[1][k][t]
                    assert (
                        abs((a + b) / 2 - cos(t * omega))
                        <= (ra + rb) / 2 + t * phase_error
                    )
        arms[name] = {"signs": records, "frequency_99_per_booked_word": freq}
    return {
        "independent_calibration_counts": phase_counts,
        "spatial": spatial_records,
        "arms": arms,
    }


def run(protocol):
    cfg = sim.read_protocol(protocol)
    geometry = sim.certified_gateways(cfg, 202)
    with np.load(TAPE, allow_pickle=False) as tape:
        meta = json.loads(str(tape["metadata"]))
        assert (meta["level"], meta["radius"], meta["sweeps"], meta["arm"]) == (
            202,
            16,
            48,
            "native",
        )
        owners = tuple(int(a) for a in tape["owners"])
        words, banks, clicks = tape["words"], tape["sign_banks"], tape["click_words"]
    common = next(i for i, word in enumerate(words) if int(word) == 0)
    cases = [("same_owner", common, loops(words[common], n)) for n in LENGTHS]
    used = {common}
    for n in (5, 8):
        i, path = next(
            (i, path)
            for i, word in enumerate(words)
            if i not in used and (path := loops(word, n)) is not None
        )
        cases.append(("held_owner", i, path))
        used.add(i)
    labs = [Station(seed) for seed in SEEDS]
    count = native_geometry(cfg, geometry, owners, words, banks)
    rows = []
    for group, i, route in cases:
        if route is None:
            raise ValueError("The registered loop enrollment changed")
        turns = np.array(
            [
                stock_word(cfg, geometry, owners[i], p, banks[:, i], clicks[:, i])
                for p in route
            ]
        )
        rows.append(
            {
                "group": group,
                "owner": str(owners[i]),
                "ports": route,
                "stations": [measure_loop(lab, turns) for lab in labs],
            }
        )
    assert sum(lab.bins for lab in labs) < FAMILY
    return {
        "level": 202,
        "seeds": SEEDS,
        "shots_per_detector_setting": SHOTS,
        "family_alpha": 0.01,
        "family_envelope": FAMILY,
        "bounded_detector_bins": sum(lab.bins for lab in labs),
        "host_tape_sha256": sha256(TAPE.read_bytes()).hexdigest(),
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "enrollment_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "geometry": count,
        "loops": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run(args.protocol)
    payload = (json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n").encode()
    receipt = HERE / "records.json.gz"
    if args.write:
        with receipt.open("xb") as out:
            out.write(gzip.compress(payload, mtime=0))
    elif gzip.decompress(receipt.read_bytes()) != payload:
        raise SystemExit("Level-202 wavelength and clock records differ")
    print(data["geometry"])
    print("Matched loop lengths", [len(row["ports"]) for row in data["loops"]])


if __name__ == "__main__":
    main()
