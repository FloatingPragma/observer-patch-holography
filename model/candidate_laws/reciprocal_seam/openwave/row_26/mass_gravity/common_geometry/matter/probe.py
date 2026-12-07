"""Release an independently counted vacancy once on a two-owner source-facing guide."""

import argparse
from fractions import Fraction as Q
from itertools import product
import json
from math import factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...stress import park
from ...stress.strain import spectroscopy as spec

HERE = Path(__file__).resolve().parent
SHOTS = 2**24
EPS = sqrt(log(2 * (3 * 4 * 2 * 5 + 3 * 2 * 8) / 0.01) / (2 * SHOTS))
TIMES = (0.25, 0.5)


def snapshots(key, left, right, guard_key, inner, outer):
    ((flip, c),) = park.reservoir.update(key, left, right, park.reservoir.exchange)
    assert c == 1

    def put_probe(base, u):
        stocks = dict(base[0])
        assert stocks.get(inner, 4) == stocks.get(outer, 4) == 4
        stocks[u] = 0
        return park.reservoir.seal(stocks, dict(base[1]), base[2])

    return [
        [put_probe(source, u) for source in locations for u in (inner, outer)]
        for locations in ((flip, key), (guard_key,))
    ]


def exact_column_block(basis, bonds, held):
    columns = [park.generator({key: Q(1)}, bonds, held) for key in basis]
    assert all(col.keys() <= set(basis) for col in columns)
    return [[col.get(key, 0) for col in columns] for key in basis]


def apparatus(row, panel, source, tour):
    at = spec.st.services(row)
    left, right = panel["controls"]["dimer"]
    guard = panel["guard"]
    schedule = spec.st.booking(source["roles"])
    donors = source["charge_matched_reference"]["positive_charge_owners"]
    waves = [
        park.reservoir.opening(schedule, donors, at, s, right)
        for s in product((0, 1), repeat=2)
    ]
    origins = set().union(*(w.keys() for w in waves))

    def clean(u):
        return all(dict(k[0]).get(u, 4) == 4 for k in origins)

    ends = (left, right)
    spectators = [
        min(v for v in at(u) if v not in {*ends, guard, *at(guard)} and clean(v))
        for u in ends
    ]
    inner = spectators[0]
    outer = min(
        v
        for v in at(inner)
        if v not in {*ends, guard} and clean(v) and not set(at(v)) & {*ends, guard}
    )
    rail = park.reservoir.edge(inner, outer)
    crossings = {
        (a, b) for a in (left, right, guard) for b in (inner, outer) if b in at(a)
    }
    assert crossings == {(left, inner)}
    contacts = [park.reservoir.edge(u, v) for u, v in zip(ends, spectators)]
    original = set(map(tuple, panel["controls"]["parked_bonds"]))
    guide = {park.reservoir.edge(u, v) for u in rail for v in at(u)} - {rail}
    held = (original | guide) - {rail}
    paths = list(zip(tour, tour[1:]))
    matrices = {}
    for key in origins:
        moved = key
        for edge in paths + paths[-2::-1]:
            ((moved, f),) = park.reservoir.update(moved, *edge, park.reservoir.exchange)
            assert f == 1
        sectors = snapshots(key, left, right, moved, inner, outer)
        bonds = park.occupied_bonds(sectors[0] + sectors[1], at)
        for name, indices in spec.SETTINGS.items():
            active = bonds - {contacts[i] for i in indices}
            base, guarded = [exact_column_block(b, active, held) for b in sectors]
            # Subtract one common energy for both sources, retaining the guard
            # offset. Both spectator load channels remain in the true generator
            # whenever they are not explicitly withdrawn.
            zero = base[3][3]

            def normalize(matrix):
                return [
                    [int(2 * (v - (zero if i == j else 0))) for j, v in enumerate(r)]
                    for i, r in enumerate(matrix)
                ]

            pair = [normalize(base), normalize(guarded)]
            assert all(
                Q(x, 2) == H[i][j] - (zero if i == j else 0)
                for reduced, H in zip(pair, (base, guarded))
                for i, r in enumerate(reduced)
                for j, x in enumerate(r)
            )
            assert matrices.setdefault(name, pair) == pair
    assert len(origins) == 64
    return dict(
        dimer=list(ends),
        guard=guard,
        rail_from_inner_to_outer=[inner, outer],
        private_holds=sorted(guide - original),
        withdrawn_contacts=contacts,
        distinct_fine_openings=len(origins),
        twice_generator=matrices,
    )


def parity_difference_series(H):
    M = [[Q(x, 2) for x in r] for r in H]
    rows = []
    for sign in (1, -1):
        powers = [[Q(0), Q(1), Q(0), Q(sign)]]
        for _ in range(6):
            powers.append([sum(a * b for a, b in zip(r, powers[-1])) for r in M])
        rows.append(
            [
                sum(
                    (-1) ** (n // 2 + a)
                    * sum(powers[a][u] * powers[n - a][u] for u in (0, 2))
                    / (2 * factorial(a) * factorial(n - a))
                    for a in range(n + 1)
                )
                for n in (0, 2, 4, 6)
            ]
        )
    return [a - b for a, b in zip(*rows)]


def predict(matrices, t):
    src, ctrl = [np.array(h) / 2 for h in matrices]
    # With the released probe still at its outer launch site the source block
    # retains the stationary-source eigenbasis, including signed detuning.
    _, vectors = np.linalg.eigh(src[np.ix_([1, 3], [1, 3])])
    paths = expm(-1j * t * src)[np.ix_([0, 2], [1, 3])]
    gu = expm(-1j * t * ctrl)
    modes = [vectors[:, 0], vectors[:, 1], np.array([1, 0]), np.array([0, 1])]
    probs = [float(np.linalg.norm(paths @ m) ** 2) for m in modes] + [
        float(abs(gu[0, 1]) ** 2)
    ]
    return dict(zip(("lower", "upper", "left", "right", "guard"), probs))


def port_times(bank):
    x, y = np.moveaxis(np.asarray(bank) / SHOTS - 1 / 6, 2, 0)
    step = np.arctan2(y, x)[1] - np.arctan2(y, x)[0]
    tolerance = 2 * np.arcsin(sqrt(2) * EPS / spec.GAIN)
    assert np.all(step > tolerance) and np.all(step + tolerance < np.pi)
    bounds = list(
        map(
            float,
            [max((step - tolerance) / spec.GAPS), min((step + tolerance) / spec.GAPS)],
        )
    )
    assert bounds[0] < bounds[1]
    return bounds


def acquire(archive):
    parked = spec.pinned(spec.HERE.parent / "park.json", spec.PARK_SHA)
    tr = spec.pinned(spec.INPUT / "sphere-transfer.json", spec.TRANSFER_SHA)
    tours = spec.pinned(spec.INPUT / "joint-exterior.json", spec.JOINT_SHA)
    rng = np.random.default_rng(26074028)
    chip = spec.hand_chip()
    panels = {}
    for name in parked["manifests"]:
        if name == "level2":
            _, row = spec.st.small_rows(archive, name)
            level = name
            p = parked["panels"][name]
            info = next(
                s
                for s in tr["small_spheres"][name]["sources"]
                if s["roles"][2] == p["guard"]
            )
        else:
            row = spec.st.mounted_rows(archive, int(name.split("-r")[1]))
            level = "level202"
            p = parked["panels"]["level202-r3000"]
            info = tr[level]
        witness = apparatus(
            row, p, info, tours[level]["material"]["reservoirs"][2]["route"]
        )
        clocks = [
            rng.binomial(SHOTS, spec.port_readings(chip, t)).tolist() for t in TIMES
        ]
        bounds = [port_times(b) for b in clocks]
        settings = {}
        for setting, matrices in witness["twice_generator"].items():
            grid = matrices[0]
            mixed = Q(grid[0][0] - grid[1][1] - grid[2][2] + grid[3][3], 2)
            assert mixed == (-16 if setting in ("intact", "right") else 0)
            assert all(
                grid[i][j] == (-1 if (i ^ j) in (1, 2) else 0)
                for i, j in product(range(4), repeat=2)
                if i != j
            )
            # Before the guide release, parking its one reciprocal exchange
            # removes 1/2 from every launch energy (distinct stocks in both
            # copies). The same correction cancels in this matched weight.
            guard_outer = Q(matrices[1][1][1], 2)
            blank_outer = Q(grid[1][1] + grid[3][3], 4)
            signed_weight = guard_outer - blank_outer
            assert signed_weight == Q(-1, 2) + 4 * len(spec.SETTINGS[setting])
            coeff = parity_difference_series(grid)
            if setting == "intact":
                assert coeff[:3] == [0, 0, 0] and coeff[3] != 0
            trials = []
            for t, interval in zip(TIMES, bounds):
                true = predict(matrices, t)
                observed = {
                    key: int(rng.binomial(SHOTS, prob)) for key, prob in true.items()
                }
                forecast = predict(matrices, sum(interval) / 2)
                radius = (interval[1] - interval[0]) / 4 + EPS
                for key in true:
                    assert abs(observed[key] / SHOTS - forecast[key]) < radius
                if name == "level2" and setting == "intact" and t == TIMES[-1]:
                    assert observed["lower"] - observed["upper"] > 2 * EPS * SHOTS
                if name != "level2" and setting == "intact" and t == TIMES[-1]:
                    assert observed["upper"] - observed["lower"] > 2 * EPS * SHOTS
                if mixed == 0:
                    assert (
                        max(
                            true[k]
                            for k in ("lower", "upper", "left", "right", "guard")
                        )
                        - min(
                            true[k]
                            for k in ("lower", "upper", "left", "right", "guard")
                        )
                        < 1e-12
                    )
                change = (observed["lower"] - observed["upper"]) / SHOTS
                trials.append(
                    dict(
                        observed_inner=observed,
                        forecast_at_decoded_midpoint={
                            k: round(v, 10) for k, v in forecast.items()
                        },
                        forecast_plus_count_halfwidth=round(radius + 1e-9, 9),
                        measured_lower_minus_upper=[
                            round(change - 2 * EPS - 1e-9, 9),
                            round(change + 2 * EPS + 1e-9, 9),
                        ],
                    )
                )
            settings[setting] = dict(
                matched_guard_minus_mean_blank_at_launch=str(signed_weight),
                mixed_load=mixed.numerator,
                parity_difference_coefficients_through_six=list(map(str, coeff)),
                appointments=trials,
            )
        panels[name] = dict(
            apparatus=witness,
            clock_owner=p["reservoir"],
            clock_counts=clocks,
            local_duration_intervals=bounds,
            settings=settings,
        )
    return dict(
        release=parked["release"],
        manifests=parked["manifests"],
        source_receipt_sha256=spec.PARK_SHA,
        seed=26074028,
        shots=SHOTS,
        joint_coverage=0.99,
        panels=panels,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=spec.st.DEFAULT)
    cli.add_argument("--write", action="store_true")
    arg = cli.parse_args()
    text = json.dumps(acquire(arg.archive), indent=2) + "\n"
    target = HERE / "probe.json"
    if arg.write:
        target.write_text(text)
    elif target.read_text() != text:
        raise SystemExit("Different free probe readings.")
    print(
        "Verified a free vacancy release, held clock reading and disconnected-source control on three panels."
    )
