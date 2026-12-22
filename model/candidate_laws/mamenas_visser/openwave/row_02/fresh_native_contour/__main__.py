"""Compare fresh closed-contour decisions and refund work on archived gateway stocks."""

import argparse
from functools import cache
import gzip
import json
from itertools import combinations
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..native_handed_field import __main__ as handed
from ..native_lender_calibration import __main__ as native

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (552011, 552013)
SHOTS = 2**24
TOL = native.TOL
CONTACTS = ((0, 2), (2, 3), (3, 0))


@cache
def appliance(edge):
    return native.apparatus(edge)


def enroll(excerpts, target_address):
    owner, target = target_address
    excerpt = excerpts[str(owner)]
    word = sphere.first_word(excerpt)
    prohibited = {p for o, p, _ in handed.AUXILIARIES if o == owner}
    labels = set(mv.LABELLING)
    compatible = [
        p
        for p in range(12)
        if p != target
        and p not in prohibited
        and not word[p]
        and tuple(sorted((target, p))) in labels
    ]
    a, b = next((p, q) for p, q in combinations(compatible, 2) if (p, q) in labels)
    contour = (target, a, b)
    edges = tuple(
        tuple(sorted((i, j))) for i, j in zip(contour, (a, b, target), strict=True)
    )
    stocks = [
        np.r_[native.gateway.material(excerpt, p, 0), np.zeros(3)] for p in (a, b)
    ]
    return {
        "target_and_neighbours": [[owner, p] for p in contour],
        "ordered_contacts": edges,
    }, stocks


def retain(wave, a, b, book):
    for sign in (0, 1):
        yield sign, handed.retained_contact(wave, a, b, book, sign)


def copy_address(wave):
    clear = np.zeros_like(wave)
    clear[:3] = wave[:3]
    return clear, wave - clear


def cold_stock(params, spectators, upper):
    frame = params[3]
    left, right = frame[:, 0], frame[:, 3]
    if upper:
        left, right = left.conj(), right.conj()
    return np.einsum("i,j,k,l->ijkl", left, right, *spectators), left, right


def tracks(params, spectators, triangle, upper, copied=False):
    source, clear, mark = cold_stock(params, spectators, upper)
    held = {
        (first,): list(copy_address(wave)) if copied else [wave]
        for first, wave in retain(source, 0, 1, params[2])
    }
    layers = [held]
    for (a, b), turn in zip(CONTACTS, triangle, strict=True):
        following = {
            (*path, sign): [
                handed.retained_contact(wave, a, b, turn, sign) for wave in waves
            ]
            for path, waves in held.items()
            for sign in (0, 1)
        }
        total = sum(
            np.linalg.norm(wave) ** 2 for waves in following.values() for wave in waves
        )
        np.testing.assert_allclose(total, 1, atol=TOL, rtol=0)
        layers.append(following)
        held = following
    return layers, clear, mark


def decode_layer(layer, clear, mark, bias, scalar=0):
    rows = []
    coherence = 0j
    accepted = 0
    for path, waves in layer.items():
        signs = np.zeros(3)
        for wave in waves:
            no_move = np.einsum("i,j,ijkl->kl", clear.conj(), mark.conj(), wave)
            move = (1 - 2 * path[0]) * np.einsum(
                "i,j,ijkl->kl", mark.conj(), clear.conj(), wave
            )
            move *= np.exp(1j * scalar)
            projected = np.linalg.norm(no_move) ** 2 + np.linalg.norm(move) ** 2
            complement = np.linalg.norm(wave) ** 2 - projected
            signs += [
                np.linalg.norm(no_move + np.exp(1j * bias) * move) ** 2 / 2,
                np.linalg.norm(no_move - np.exp(1j * bias) * move) ** 2 / 2,
                complement,
            ]
            coherence += 2 * np.vdot(no_move, move)
            accepted += projected
        rows.append(signs)
    result = np.array(rows)
    np.testing.assert_allclose(result.sum(), 1, atol=TOL, rtol=0)
    return result, coherence, accepted


def phase_quote(rng, stage, calibration, true_gap, upper, scalar=0):
    material, clear, mark = stage
    direction = -1 if upper else 1
    phase = direction * handed.BIAS_STEPS * true_gap
    books = [
        decode_layer(material, clear, mark, sign * phase, scalar) for sign in (-1, 1)
    ]
    histories = list(material)
    banks = [counts(rng, row[0], SHOTS) for row in books]
    exact = books[0][1]
    summary = {
        "native_sign_history": histories,
        "sign_and_complement_counts": [x.tolist() for x in banks],
        "computed_coherence": [float(exact.real), float(exact.imag)],
        "computed_block_acceptance": float(books[0][2]),
    }
    measured_phase = (
        direction
        * handed.BIAS_STEPS
        * (calibration[0]["spacing"] - calibration[1]["spacing"])
    )
    expected_error = handed.BIAS_STEPS * sum(x["radius"] for x in calibration)
    divide = np.sin(measured_phase)
    if abs(divide) <= expected_error:
        return summary
    delta = (banks[0][:, 0].sum() - banks[1][:, 0].sum()) / SHOTS
    quadrature = delta / divide
    error = (2 * radius(SHOTS) + abs(quadrature) * expected_error) / (
        abs(divide) - expected_error
    )
    assert abs(quadrature - exact.imag) <= error
    return {
        **summary,
        "quadrature": float(quadrature),
        "quadrature_radius": float(error),
    }


def ordinary_law(params, spectators, triangle):
    _, _, gateway, frame = params
    inputs = (frame[:, 0], frame[:, 3], *spectators)
    books = {(): (1.0, inputs)}
    for (a, b), turns in zip(((0, 1), *CONTACTS), (gateway, *triangle), strict=True):
        states = {}
        for prefix, (weight, waves) in books.items():
            contrast = abs(np.vdot(waves[a], waves[b])) ** 2
            for s, unitary in enumerate(turns):
                current = list(waves)
                current[a], current[b] = unitary @ waves[a], unitary @ waves[b]
                states[(*prefix, s)] = (
                    (1 + (1 - 2 * s) * contrast) * weight / 2,
                    current,
                )
        books = states
    result = [value[0] for value in books.values()]
    np.testing.assert_allclose(sum(result), 1, atol=TOL, rtol=0)
    return result


def fresh_sign_range(layers):
    chances = []
    for before, after in zip(layers, layers[1:]):
        for tape, waves in before.items():
            n = sum(np.linalg.norm(wave) ** 2 for wave in waves)
            if n > TOL:
                chances.append(
                    float(
                        sum(np.linalg.norm(wave) ** 2 for wave in after[(*tape, 0)]) / n
                    )
                )
    return [min(chances), max(chances)]


def contours(rng, params, spectators, triangle):
    _, rails, turns, _ = params
    calibration = handed.independent_clock(rng, rails, turns[1])
    true_gap = rails[0][1] - rails[1][1]
    positive, ground_clear, ground_mark = tracks(params, spectators, triangle, False)
    negative, upper_clear, upper_mark = tracks(params, spectators, triangle, True)
    repeated = []
    for a, b in zip(positive, negative, strict=True):
        for key, values in a.items():
            np.testing.assert_allclose(values, np.conj(b[key]), atol=TOL, rtol=0)
        readings = [
            phase_quote(rng, x, calibration, true_gap, upper)
            for upper, x in enumerate(
                ((a, ground_clear, ground_mark), (b, upper_clear, upper_mark))
            )
        ]
        exact = np.array([row["computed_coherence"] for row in readings])
        np.testing.assert_allclose(exact[0, 1], -exact[1, 1], atol=TOL, rtol=0)
        if abs(true_gap) > TOL:
            cold, high = (row["quadrature"] for row in readings)
            bound = sum(row["quadrature_radius"] for row in readings) / 2
            summary = {
                "orbital_even": (cold + high) / 2,
                "orbital_odd": (cold - high) / 2,
                "radius": bound,
            }
            assert abs(summary["orbital_even"]) <= bound
        else:
            summary = None
        repeated.append({"count_banks": readings, "signed_pair": summary})
    written, _, _ = tracks(params, spectators, triangle, False, copied=True)
    written_phase = phase_quote(
        rng, (written[-1], ground_clear, ground_mark), calibration, true_gap, False
    )
    # Cold amplitude is identified with the *present* charge. Once its
    # original address is copied, a closed contour may create fresh
    # coherence only if it can move the mark to the other owner.
    assert abs(written_phase["computed_coherence"][1]) <= TOL
    controls = []
    if abs(true_gap) > TOL:
        for sign in (1, -1):
            read = [
                phase_quote(rng, x, calibration, true_gap, j, scalar=sign * true_gap)
                for j, x in enumerate(
                    (
                        (positive[-1], ground_clear, ground_mark),
                        (negative[-1], upper_clear, upper_mark),
                    )
                )
            ]
            observed = sum(row["quadrature"] for row in read) / 2
            actual = sum(row["computed_coherence"][1] for row in read) / 2
            error = sum(row["quadrature_radius"] for row in read) / 2
            assert abs(observed - actual) <= error
            if abs(actual) > 0.0075:
                assert observed * np.sign(actual) > error
            controls.append(
                {
                    "independent_count_banks": read,
                    "orbital_even": observed,
                    "computed_orbital_even": actual,
                    "radius": error,
                }
            )
        np.testing.assert_allclose(
            controls[0]["computed_orbital_even"],
            -controls[1]["computed_orbital_even"],
            atol=TOL,
            rtol=0,
        )
    return {
        "calibration": calibration,
        "prefixes": repeated,
        "computed_fresh_plus_probability_range": fresh_sign_range(positive),
        "copied_address": written_phase,
        "ordinary_sign_counts": counts(
            rng, ordinary_law(params, spectators, triangle), SHOTS
        ).tolist(),
        "supplied_scalar_sensitivity": controls,
    }


def locations(wave):
    for port in range(4):
        selections = tuple(slice(3, 6) if p == port else slice(3) for p in range(4))
        new = np.zeros_like(wave)
        new[selections] = wave[selections]
        yield port, new


def spectrum(frame, wave):
    transformed = handed.on_port(
        handed.on_port(wave, frame.conj().T, 0), frame.conj().T, 1
    )
    return (abs(transformed) ** 2).sum(axis=(2, 3))


def work_law(params, spectators, triangle, enabled):
    _, _, turn, frame = params
    source, _, _ = cold_stock(params, spectators, False)
    stages = []
    for first, initial in retain(source, 0, 1, turn) if enabled else [(-1, source)]:
        for entry, after_loan in locations(initial):
            if np.linalg.norm(after_loan) <= TOL:
                continue
            first_read = spectrum(frame, after_loan)
            bare = [((), after_loan)]
            for (a, b), book in zip(CONTACTS, triangle, strict=True):
                bare = [
                    (path + (sign,), result)
                    for path, wave in bare
                    for sign, result in retain(wave, a, b, book)
                ]
            for path, occupancy in bare:
                for held, quarter in locations(occupancy):
                    p = np.linalg.norm(quarter) ** 2
                    if p <= TOL**2:
                        continue
                    read = spectrum(frame, quarter)
                    refund = (
                        retain(quarter, 0, 1, turn)
                        if enabled and held == 0
                        else [(-1, quarter)]
                    )
                    for sign, returning in refund:
                        for end, outcome in locations(returning):
                            probability = float(np.linalg.norm(outcome) ** 2)
                            if probability <= TOL**2:
                                continue
                            last = spectrum(frame, outcome)
                            if sign != -1:
                                same_stock = read if held == end else read.T
                                np.testing.assert_allclose(
                                    last / probability, same_stock / p, atol=TOL, rtol=0
                                )
                            stages.append(
                                (
                                    [first, entry, list(path), held, sign, end],
                                    probability,
                                    [
                                        first_read / first_read.sum(),
                                        read / p,
                                        last / probability,
                                    ],
                                )
                            )
    np.testing.assert_allclose(sum(p for _, p, _ in stages), 1, atol=TOL, rtol=0)
    return stages


def work_read(rng, stages, calibration):
    values = np.concatenate([row["spacing"] * np.arange(3) for row in calibration])
    error = sum(row["radius"] for row in calibration)
    banks = counts(rng, [probability for _, probability, _ in stages], SHOTS)
    outcomes = []
    total = np.zeros(3)
    earned = np.zeros(3)
    for n, (line, _, charts) in zip(banks, stages, strict=True):
        if not n:
            outcomes.append({"history": line, "starts": 0})
            continue
        spectra = [counts(rng, law, int(n)) for law in charts]
        endpoint = [
            float(np.sum((values[:, None] + values[None, :]) * read) / n)
            for read in spectra
        ]
        total += n * np.array(endpoint)
        exact = [(values[:, None] + values[None, :]) * matrix for matrix in charts]
        earned += n * np.array([np.sum(v) for v in exact])
        outcomes.append(
            {
                "history": line,
                "starts": int(n),
                "three_spectral_banks": [v.tolist() for v in spectra],
                "excitation_work": endpoint,
            }
        )
    total /= SHOTS
    earned /= SHOTS
    bound = 4 * max(abs(values)) * radius(SHOTS) + 4 * error
    assert abs(total[0]) <= bound
    assert abs(total[2] - total[1]) <= bound
    assert abs(earned[2] - earned[1]) <= TOL
    return {
        "histories": outcomes,
        "per_start_mean_excitation": total.tolist(),
        "per_start_observed_loan_work": float(total[0]),
        "per_start_observed_refund_work": float(total[2] - total[1]),
        "radius": bound,
    }


def acquire(archive):
    earlier = json.loads(gzip.decompress(native.RECEIPT.read_bytes()))
    excerpts, _, inputs = native.enroll(archive, earlier)
    assert excerpts == earlier["archive_excerpts"]
    preparations = [
        enroll(excerpts, target) for _, target in (*native.GATES, native.DEGENERATE)
    ]
    results = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        boards = []
        for input_data, (address, stocks) in zip(inputs, preparations, strict=True):
            params = appliance(input_data[0])
            triangle = [appliance(e)[2] for e in address["ordered_contacts"]]
            measured = contours(rng, params, stocks, triangle)
            limits = measured["calibration"]
            work = {
                str(use): work_read(
                    rng, work_law(params, stocks, triangle, use), limits
                )
                for use in (False, True)
            }
            boards.append(
                {
                    "ordered_contour": address,
                    "fresh_reads": measured,
                    "separate_work": work,
                }
            )
        lot_rng = np.random.default_rng(seed + 1)
        repeated = [
            {
                str(use): work_law(
                    appliance(row[0]),
                    stocks,
                    [appliance(edge)[2] for edge in addr["ordered_contacts"]],
                    use,
                )
                for use in (False, True)
            }
            for row, (addr, stocks) in zip(inputs[:2], preparations[:2], strict=True)
        ]
        lots = {
            key: [
                work_read(
                    lot_rng,
                    repeated[k][str(bool(int(bit)))],
                    boards[k]["fresh_reads"]["calibration"],
                )
                for k, bit in enumerate(key)
            ]
            for key in ("00", "10", "01", "11")
        }
        totals = {
            key: [
                sum(arm["per_start_mean_excitation"][i] for arm in read)
                for i in range(3)
            ]
            for key, read in lots.items()
        }
        connected = [
            totals["11"][i] - totals["10"][i] - totals["01"][i] + totals["00"][i]
            for i in range(3)
        ]
        connected_bound = sum(arm["radius"] for read in lots.values() for arm in read)
        assert max(abs(value) for value in connected) <= connected_bound
        results.append(
            {
                "seed": seed,
                "gateways": boards,
                "four_disjoint_work_lots": lots,
                "connected_recorded_work": {
                    "contrasts": connected,
                    "radius": connected_bound,
                },
            }
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "native_lender_sha256": digest(native.RECEIPT),
        "handed_reader_sha256": digest(handed.RECEIPT),
        "starts_per_bank": SHOTS,
        "stations": results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the authenticated formation archive")
    result = acquire(args.archive)
    raw = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != raw:
        raise SystemExit("Fresh contour receipt differs from the replay")
    for station in result["stations"]:
        for gateway in station["gateways"]:
            read = gateway["fresh_reads"]
            work = gateway["separate_work"]["True"]
            print(
                gateway["ordered_contour"],
                read["prefixes"][-1]["signed_pair"],
                [
                    (d["orbital_even"], d["radius"])
                    for d in read["supplied_scalar_sensitivity"]
                ],
                work["per_start_mean_excitation"],
                work["per_start_observed_refund_work"],
            )


if __name__ == "__main__":
    main()
