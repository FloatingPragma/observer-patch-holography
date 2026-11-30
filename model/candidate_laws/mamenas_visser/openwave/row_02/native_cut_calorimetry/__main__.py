"""Read the archived marked orbital and its native release at the split-return cut."""

import argparse
from functools import cache
import gzip
from itertools import pairwise
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.mamenas_visser_formation import dynamic_slice
from model.candidate_laws.mamenas_visser import candidate as mv

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..closed_return_cycle import __main__ as cycle
from ..singleton_removal import measure as removal

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (528013, 528017)
STARTS = 2**14
SHOTS = 2**20
CUT_SEAM = (0, 1)
CLOCK_T = 2.0
RUNGS = np.arange(3)
TOL = cycle.split.TOL


@cache
def turns(p, q):
    # One retained comparison supplies one of the eight sign slots. The
    # other slots use explicit plus references. Keep the incoming stock.
    operators = np.asarray([dynamic_slice.rotation(p, q, n)[3:, 3:] for n in (0, 1)])
    np.testing.assert_array_equal(operators.imag, 0)
    return operators.real


def move(rng, path, addresses, stocks, offered):
    cohorts = offered.copy()
    position = np.zeros(len(cohorts), dtype=np.int16)
    bookings = []
    for hop, (tail, end) in enumerate(pairwise(path)):
        matrices = turns(addresses[tail][1], addresses[end][1])
        waiting = np.flatnonzero(cohorts)
        cohort = cohorts.copy()
        banks = []
        for _ in range(cycle.split.ATTEMPTS):
            verdict = rng.integers(0, 4, size=len(waiting))
            banks.append(np.bincount(verdict, minlength=4).tolist())
            negative = waiting[verdict >= 2]
            stocks[negative] = stocks[negative] @ matrices[1].T
            advance = (verdict & 1) == 1
            position[waiting[advance]] = hop + 1
            waiting = waiting[~advance]
        cohort[waiting] = False
        cohorts = cohort
        bookings.append(
            {"contact": [tail, end], "sign_disposition": banks, "refused": len(waiting)}
        )
    np.testing.assert_allclose(np.sum(stocks**2, axis=1), 1, atol=TOL, rtol=0)
    assert np.array_equal(cohorts, offered & (position == len(path) - 1))
    return cohorts, position, bookings


def calibrate(rng, basis, gap):
    gamma, delta = mv.cell_seam_terms(CUT_SEAM)
    contrast = mv.CONTRAST_RANGE[1]
    generator = -mv.THETA * (1j * contrast * gamma + contrast**2 * delta)
    unitary = expm(-1j * CLOCK_T * generator[3:, 3:])
    d = basis.conj().T @ unitary @ basis
    np.testing.assert_allclose(d, np.diag(d.diagonal()), atol=TOL, rtol=0)
    phases = []
    readings = []
    for j in (0, 1):
        line = d[j, j] * d[j + 1, j + 1].conjugate()
        probabilities = (1 + np.array([line.real, line.imag])) / 2
        rate = rng.binomial(SHOTS, np.round(probabilities, 13))
        x, y = 2 * rate / SHOTS - 1
        unit_error = 2 * radius(SHOTS)
        phase_err = np.arcsin(np.sqrt(2) * unit_error / np.hypot(x, y))
        value = np.arctan2(y, x) / CLOCK_T
        assert abs(value - gap) <= phase_err / CLOCK_T
        readings.append((value, phase_err / CLOCK_T))
        phases.append(rate.tolist())
    return {"quadrature_counts": phases, "adjacent_gaps_and_errors": readings}


def instrument(stocks, basis, rotations):
    rho = stocks.T @ stocks.conj() / len(stocks)
    direct = np.diag(basis.conj().T @ rho @ basis).real.clip(0)
    axes = np.einsum("ij,jk->ik", stocks, basis.conj())
    np.testing.assert_allclose(
        np.mean(np.abs(axes) ** 2, axis=0), direct, atol=TOL, rtol=0
    )
    if np.isrealobj(stocks):
        np.testing.assert_allclose(direct[0], direct[2], atol=TOL, rtol=0)
    cold = basis[:, 0]

    # One branch column per input eigenline. Matched stores conserve the
    # independently clocked sum on every terminal rung record.
    columns = np.zeros((3, 2, 3, 2, 3, 3), complex)
    for start in RUNGS:
        for s, n, first in removal.store_branches(
            basis[:, start], cold, basis, rotations
        ):
            for t, m, last in removal.store_branches(first, cold, basis, rotations):
                columns[start, s, n, t, m] = basis.conj().T @ last
    _, n, _, m, final = np.indices(columns.shape[1:])
    total = n + m + final
    for start in RUNGS:
        np.testing.assert_allclose(columns[start][total != start], 0, atol=TOL, rtol=0)
    refund = np.einsum("i,i...->...", direct, np.abs(columns) ** 2)
    np.testing.assert_allclose(
        np.bincount(total.ravel(), weights=refund.ravel(), minlength=7)[:3],
        direct,
        atol=TOL,
        rtol=0,
    )
    return direct, refund, total


def read_cut(rng, stocks, basis, rotations):
    direct, refund, total = instrument(stocks, basis, rotations)
    cuts = counts(rng, direct, SHOTS)
    releases = counts(rng, refund, SHOTS)
    _, first, _, second, remaining = np.indices(refund.shape)
    read = {
        "direct": float(RUNGS @ cuts / SHOTS),
        "released_to_stores": float(np.sum((first + second) * releases) / SHOTS),
        "residual": float(np.sum(remaining * releases) / SHOTS),
        "release_plus_residual": float(np.sum(total * releases) / SHOTS),
    }
    error = 2 * radius(SHOTS)
    assert abs(read["direct"] - read["release_plus_residual"]) <= 2 * error
    assert np.sum(releases[total > 2]) == 0
    return {
        "rung_counts": cuts.tolist(),
        "release_sign_and_rung_counts": releases.tolist(),
        "means": read,
        "mean_error": error,
    }


def station(rng, paths, addresses, sources, rails, rotations):
    basis, gap = rails[1]
    tagged = []
    ordinary = []
    for path, source in zip(paths, sources, strict=True):
        raw = np.broadcast_to(source, (STARTS, 3)).copy()
        arm = move(rng, path[::-1], addresses, raw, np.ones(STARTS, dtype=bool))
        tagged.append((raw, arm))
        # Deleting the other output of the comparison is the registered
        # ordinary delivery. No turn moves an initial sector projection.
        ordinary.append(counts(rng, [0.5, 0, 0.5, 0], STARTS).tolist())
    calibrated = [calibrate(rng, basis, gap) for _ in paths]
    references = {
        name: read_cut(rng, basis[:, [j]].T, basis, rotations)
        for name, j in (("cold_mark", 0), ("upper_mark", 2))
    }
    assert references["cold_mark"]["means"]["release_plus_residual"] == 0
    assert references["upper_mark"]["means"]["release_plus_residual"] == 2
    common = tagged[0][1][0] & tagged[1][1][0]
    arrivals = [
        {
            "formation": read_cut(rng, source[None, :], basis, rotations),
            "at_return": read_cut(rng, stock[common], basis, rotations),
            "initial_return_tape": trace[2],
            "initial_return_contacts": np.bincount(
                trace[1], minlength=len(path)
            ).tolist(),
        }
        for source, (stock, trace), path in zip(sources, tagged, paths, strict=True)
    ]
    lots = {}
    for label, enabled in cycle.LOTS.items():
        held_stocks = [stock.copy() for stock, _ in tagged]
        selected = common.copy()
        trials = []
        for k, path in enumerate(paths):
            if enabled[k]:
                offered = selected.copy()
                arrived, position, bookings = move(
                    rng, path, addresses, held_stocks[k], offered
                )
                selected &= arrived
                trials.append(
                    {
                        "offered": int(offered.sum()),
                        "not_offered": int((~offered).sum()),
                        "stops_by_address": np.bincount(
                            position[offered], minlength=len(path)
                        ).tolist(),
                        "attempts": bookings,
                    }
                )
            else:
                trials.append(
                    {"offered": 0, "not_offered": STARTS, "parked_by_design": True}
                )
        meters = [
            read_cut(rng, stock[selected], basis, rotations)
            for is_active, stock in zip(enabled, held_stocks, strict=True)
            if is_active
        ]
        totals = {
            term: sum(row["means"][term] for row in meters)
            for term in ("direct", "released_to_stores", "release_plus_residual")
        }
        for row in meters:
            for term, expect in (
                ("direct", 1),
                ("released_to_stores", 0.75),
                ("release_plus_residual", 1),
            ):
                assert abs(row["means"][term] - expect) <= row["mean_error"]
        lots[label] = {
            "matched_cut_arrivals": int(selected.sum()),
            "forward_refused_or_initial_return_refused": int((~selected).sum()),
            "loading_trace": trials,
            "meters_by_active_station": meters,
            "sum_rungs": totals,
        }
    connected = {}
    for key in ("direct", "release_plus_residual"):
        terms = [lots[k]["sum_rungs"][key] for k in cycle.LOTS]
        observed = terms[3] - terms[2] - terms[1] + terms[0]
        error = 8 * radius(SHOTS)
        assert abs(observed) <= error
        energy, energy_error = 0, 0
        for k, solo in enumerate(("10", "01")):
            gap, gap_error = np.mean(calibrated[k]["adjacent_gaps_and_errors"], axis=0)
            two = lots["11"]["meters_by_active_station"][k]["means"][key]
            one = lots[solo]["meters_by_active_station"][0]["means"][key]
            measured = two - one
            energy += gap * measured
            energy_error += (abs(gap) + gap_error) * 4 * radius(
                SHOTS
            ) + gap_error * abs(measured)
        assert abs(energy) <= energy_error
        connected[key] = {
            "rungs": observed,
            "radius": error,
            "clock_energy": float(energy),
            "clock_energy_radius": float(energy_error),
        }
    return {
        "prep_pair_both_returned": int(common.sum()),
        "ordinary_sign_disposition_first_reverse": ordinary,
        "marked_material_clocks": calibrated,
        "same_charge_energy_standards": references,
        "archived_and_returned": arrivals,
        "lots": lots,
        "connected": connected,
    }


def acquire(archive):
    _, _, paths, addresses, _, _ = cycle.enroll(archive)
    source_data = json.loads(gzip.decompress(removal.ARCHIVE.read_bytes()))
    selected = {row[0]: row for row in removal.sources(source_data)}
    names = [f"13/{addresses[path[-1]][0]}/{addresses[path[-1]][1]}" for path in paths]
    stocks = [selected[key][2] for key in names]
    for stock in stocks:
        np.testing.assert_array_equal(stock.imag, 0)
    assert all(selected[key][1] == CUT_SEAM for key in names)
    rails, rotations = removal.instrument(CUT_SEAM, "native")
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "split_return_sha256": digest(cycle.split.RECEIPT),
        "source_sha256": digest(removal.ARCHIVE),
        "selected_archive_preparations": names,
        "starts_per_transport_lot": STARTS,
        "starts_per_count_bank": SHOTS,
        "rung_meters_radius": 2 * radius(SHOTS),
        "clock_exposure": CLOCK_T,
        "calorimeter_seam": CUT_SEAM,
        "stations": [
            station(
                np.random.default_rng(seed),
                paths,
                addresses,
                [stock.real for stock in stocks],
                rails,
                rotations,
            )
            for seed in SEEDS
        ],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the original formation archive")
    result = acquire(args.archive)
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != payload:
        raise SystemExit("Native cut receipts disagree with replay")
    for station_entry in result["stations"]:
        print("Prepared", station_entry["prep_pair_both_returned"])
        for lot, row in station_entry["lots"].items():
            print(lot, row["matched_cut_arrivals"], row["sum_rungs"])
        print("Connected", station_entry["connected"])
        print(
            "Clocks",
            [
                clock["adjacent_gaps_and_errors"]
                for clock in station_entry["marked_material_clocks"]
            ],
        )


if __name__ == "__main__":
    main()
