"""Compare mobile released walls with and without virtual multi-wall exchanges."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import cos, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

from . import long_wave as reader
from . import long_wave_operator as native
from . import measure as meter
from .length_bound import certify_frame, real_cosine, square_root


HERE = Path(__file__).resolve().parent
SEED = 918230
PROTOCOL = HERE / "MOBILE_CONTROL_PROTOCOL.md"
SOURCE_INPUTS = (
    PROTOCOL,
    Path(__file__),
    HERE / "long_wave.py",
    HERE / "long_wave_operator.py",
    HERE / "long_wave.json",
    HERE / "length_bound.py",
    HERE / "length_bound.json",
    HERE / "measure.py",
)
ROUNDING = reader.ROUNDING


@dataclass(frozen=True)
class Release:
    host_energy: float
    host_interval: tuple[float, float]
    host_weight: float
    host_error: float
    wall_energies: np.ndarray
    wall_intervals: tuple[tuple[float, float], ...]
    vectors: np.ndarray
    errors: tuple[float, ...]
    walls: np.ndarray
    off_band_floor: float | None


def check_changed_law():
    """Reconstruct the changed operator on the full short physical sectors."""
    for n in (4, 6, 8):
        words, index, bits = meter.physical_basis(n)
        _, degrees = native.geometry(n)
        for endpoint in (0, 2):
            stock, equals, diagonal = meter.matrix(
                words, index, bits, degrees, 0, endpoint
            )
            counts = np.sum(equals, axis=1)
            src = stock.tocoo()
            take = counts[src.row] == counts[src.col]
            changed = coo_matrix(
                (src.data[take], (src.row[take], src.col[take])), shape=stock.shape
            ).tocsr()
            assert (changed - changed.T).nnz == 0
            np.testing.assert_array_equal(changed.diagonal(), diagonal)
            assert np.count_nonzero(~take) > 0
            # Check the local flank decision directly, on all native exchanges.
            column, row = src.col[src.row != src.col], src.row[src.row != src.col]
            edge = np.argmax(bits[column] != bits[row], axis=1)
            flank_decision = equals[column, edge] != equals[column, edge + 2]
            np.testing.assert_array_equal(flank_decision, counts[column] == counts[row])
            few = np.flatnonzero(counts == endpoint // 2)
            if not endpoint:
                assert len(few) == 1
                np.testing.assert_array_equal(
                    changed[few][:, few].toarray(), [[diagonal[few[0]]]]
                )
                continue
            few = few[np.argsort(equals[few].argmax(axis=1))]
            np.testing.assert_array_equal(
                equals[few].argmax(axis=1), 2 * np.arange(n + 1)
            )
            expected = np.diag(diagonal[few])
            expected += np.diag(np.full(n, -0.5), 1) + np.diag(np.full(n, -0.5), -1)
            np.testing.assert_array_equal(changed[few][:, few].toarray(), expected)


def raw_native(n):
    host = native.build_sector(n, 0, 4)
    he, hv = native.frame(host, 1)
    hb = certify_frame(host, he, hv, dimers=n, endpoint=0)
    prepared_host = float(he[0] + host.diagonal_reference)
    host_interval = tuple(map(float, hb.lines[0].energy))
    host_weight = float(hv[0, 0] ** 2)
    host_error = float(hb.lines[0].vector_error) + ROUNDING
    del host, he, hv

    wall = native.build_sector(n, 2, 5)
    values, vectors = native.frame(wall, n + 1)
    wb = certify_frame(wall, values, vectors, dimers=n, endpoint=2)
    floor = host_interval[0] - wall.diagonal_reference - float(wb.complement_upper)
    return Release(
        prepared_host,
        host_interval,
        host_weight,
        host_error,
        values + wall.diagonal_reference,
        tuple(tuple(map(float, line.energy)) for line in wb.lines),
        vectors,
        tuple(float(line.vector_error) + ROUNDING for line in wb.lines),
        wall.walls,
        floor - ROUNDING,
    )


def arctan_bounds(argument):
    total = sum((-1) ** j * argument ** (2 * j + 1) / (2 * j + 1) for j in range(25))
    return total - argument**51 / 51, total


def pi_bounds():
    a, b = arctan_bounds(Fraction(1, 5)), arctan_bounds(Fraction(1, 239))
    return 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]


def sine_bounds(low, high):
    """A rational sine encloser on the reduced analytic wall basis."""
    if high < 0:
        low, high = sine_bounds(-high, -low)
        return -high, -low
    assert 0 <= low <= high < Fraction(22, 7)
    mid = (low + high) / 2
    value, increment = mid, mid
    for exponent in range(3, 36, 2):
        increment *= -(mid**2) / (exponent * (exponent - 1))
        value += increment
    other = value - increment * mid**2 / (36 * 37)
    width = (high - low) / 2
    return min(value, other) - width, max(value, other) + width


def mobile_release(n):
    """Exact reducing sector of the law that keeps the number of walls."""
    count = n + 1
    width = n + 2
    positive_pi = pi_bounds()
    scale = square_root(Fraction(2, width))
    c = Fraction(65, 2)
    host = float(c * (2 * n + 1) + 32 * (n // 2))
    base = Fraction(host) - c
    energies, bounds, vectors = [], [], np.empty((count, count))
    for i in range(count):
        j = i + 1
        x = tuple(h * j / width for h in positive_pi)
        lo, hi = base + real_cosine(x[1])[0], base + real_cosine(x[0])[1]
        energies.append(float((lo + hi) / 2))
        bounds.append((float(lo) - ROUNDING, float(hi) + ROUNDING))
        for a in range(count):
            factor = Fraction((j * (a + 1) + width) % (2 * width) - width, width)
            x = sorted(factor * p for p in positive_pi)
            sine = sine_bounds(*x)
            bounds_a = [(-1) ** a * u * v for u, v in product(scale, sine)]
            mid = (min(bounds_a) + max(bounds_a)) / 2
            vectors[a, i] = float(mid)
            assert max(
                abs(Fraction(vectors[a, i]) - val) for val in bounds_a
            ) < Fraction(1, 10**12)
    errors = tuple(2 * sqrt(count) / 10**12 for _ in range(count))
    # The true trigonometric columns are normalized. Normalizing a
    # represented column changes its distance to the true column by at
    # most a factor two, already included in the analytic vector error.
    vectors /= np.linalg.norm(vectors, axis=0)
    walls = np.uint64(1) << np.arange(count, dtype=np.uint64) * np.uint64(2)
    return Release(
        host,
        (host, host),
        1.0,
        0.0,
        np.asarray(energies),
        tuple(bounds),
        vectors,
        errors,
        walls,
        None,
    )


def frequency_intervals(law):
    return [
        (law.host_interval[0] - hi - ROUNDING, law.host_interval[1] - lo + ROUNDING)
        for lo, hi in law.wall_intervals
    ]


def raw_lines(n, law, rng):
    host = meter.register(law.host_energy, rng, law.host_weight, first_power=-10)
    d = n + 1
    gaps = law.host_energy - law.wall_energies
    bounds = frequency_intervals(law)
    # Each native unlike term has row sum at most C+J and nonnegative
    # diagonal dominance. Both complete spectra stay within one half
    # period of all enrolled matched-host filter centres.
    world_max = (2 * n + 1) * 33 + n * 32
    assert reader.FILTER_TICK * (world_max + 34) < pi_bounds()[0]
    projected = law.vectors[:d]
    if law.off_band_floor is None:
        # The same uniform sharp-wall mixture is exactly I/d on this
        # closed sector in every orthonormal mode basis.
        initial = np.eye(d) / d
    else:
        initial = projected.T @ projected / d
    scouts = reader.scout(rng, gaps, initial.diagonal() * law.host_weight)
    peaks = reader.select_scout_lines(scouts)
    if len(peaks) != d or np.max(abs(peaks - gaps)) >= 0.001:
        raise ValueError("The count scout did not resolve the complete admitted band")

    output = []
    for i, peak in enumerate(peaks):
        amplitude = reader.phase_filter(gaps, peak)
        filtered = (amplitude[:, None] * initial) * amplitude.conj()[None, :]
        diagonal = filtered.diagonal().real
        accepted = float(diagonal.sum())
        density = projected @ filtered @ projected.T
        clocks = reader.clock_counts(rng, gaps, diagonal, law.host_weight)
        spatial, held = reader.spatial_counts(rng, density, accepted, law.host_weight)
        error = law.errors[i]
        source_floor = max(0, np.linalg.norm(projected[:, i]) - error) ** 2 / d
        separation = [
            max(0.0, lo - peak, peak - hi)
            for j, (lo, hi) in enumerate(bounds)
            if j != i
        ]
        if law.off_band_floor is not None:
            separation.append(law.off_band_floor - peak)
        tail, acceptance_floor = reader.conditional_filter_tail(
            min(separation), max(abs(peak - x) for x in bounds[i]), source_floor
        )
        trial_tail = (
            float(diagonal[:i].sum()) + float(diagonal[i + 1 :].sum())
        ) / accepted
        condition = error + sqrt(trial_tail) + 2 * sqrt(tail)
        wall_floor = float(np.trace(density).real) / accepted - condition
        if wall_floor <= 0:
            raise ValueError("The one-wall admission probability is unresolved")
        output.append(
            {
                "scout_frequency": float(peak),
                "clock_counts": clocks,
                "spatial_counts": spatial,
                "held_sharp_addresses": held,
                "source_frequency_interval": list(bounds[i]),
                "filter_tail_upper": tail,
                "filter_acceptance_lower": acceptance_floor,
                "proof_allowances": {
                    "frequency": max(abs(gaps[i] - x) for x in bounds[i]) + ROUNDING,
                    "clock_probability": trial_tail
                    + 2 * tail
                    + 4 * meter.DRAW_PAD / (law.host_weight * accepted),
                    "spatial_probability": condition / wall_floor
                    + 4 * meter.DRAW_PAD / (law.host_weight * accepted * wall_floor),
                },
            }
        )
    return {"host_record": host, "lines": output}, scouts


def motion(n, law, rng):
    j = (n - 1) // 2
    target = 2 * (j + 3)
    remote = law.walls & np.uint64(1 << target) != 0
    # Normalize each approximate mode as in its line certificate.
    vectors = law.vectors / np.linalg.norm(law.vectors, axis=0)
    wave_error = sqrt(sum(e**2 for e in law.errors)) + ROUNDING
    spectral_error = (
        max(
            max(abs(center - actual) for actual in bound)
            for center, bound in zip(law.wall_energies, law.wall_intervals, strict=True)
        )
        + ROUNDING
    )
    out = []
    for time in (0, 1, 2, 4):
        phase = np.exp(-1j * time * (law.wall_energies - law.wall_energies[0]))
        signs = []
        for sign in (1, -1):
            coefficients = (vectors[j] + sign * 1j * vectors[j + 1]) / sqrt(2)
            evolved = vectors @ (phase * coefficients)
            probability = float(np.vdot(evolved[remote], evolved[remote]).real)
            assert 0 <= probability <= 1
            # Compare the true complete unitary with the approximate high-mode
            # map. The unrepresented true component is bounded by its norm.
            supported = max(0.0, np.linalg.norm(coefficients) - wave_error)
            omitted = (
                0.0 if law.off_band_floor is None else sqrt(max(0.0, 1 - supported**2))
            )
            epsilon = omitted + wave_error * (2 + wave_error)
            epsilon += time * spectral_error * (1 + wave_error) ** 2
            allowance = epsilon * (2 * sqrt(probability) + epsilon) + meter.DRAW_PAD
            counts = meter.count(rng, [probability, 1 - probability]).tolist()
            signs.append({"counts": counts, "probability_allowance": allowance})
        out.append({"wait": time, "signs": signs})
    return {"lower_launch_index": j, "equal_bond_observed": target, "waits": out}


def low_adjustments(certificate, n):
    return next(
        x["low_lines"]
        for x in certificate["runs"]
        if x["physical_structure"]["dimers"] == n
    )


def interval_of(values):
    values = tuple(values)
    return [min(values) - ROUNDING, max(values) + ROUNDING]


def delta(first, second):
    return [first[0] - second[1], first[1] - second[0]]


def native_coefficients(bench):
    cm, cp = bench["unlike_interval"]
    jm, jp = bench["exchange_interval"]
    assert cm > 2 * jp > 0
    first = [jm**2 / (cp + jp), jp**2 / (cm + jm)]
    second = [jm**2 / (2 * cp), jp**2 / (2 * cm)]
    rest = [cm - 2 * jp + first[0], cp - 2 * jm + first[1]]
    curvature = [jm + 4 * second[0], jp + 4 * second[1]]
    return first, second, rest, curvature


def shift_record(bound, clock):
    boundary = meter.divide(list(map(float, bound["boundary_correction"])), clock)
    remainder = meter.divide(list(map(float, bound["beyond_second_order"])), clock)
    return delta(remainder, boundary)


def meets(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def read_line(line, bench):
    pad = line["proof_allowances"]
    clock = reader.read_phase(
        line["clock_counts"],
        lambda wait: pad["clock_probability"] + wait * pad["frequency"] / 2,
    )
    frequency = meter.divide(clock, bench["clock"]["phase_frequency_interval"])
    q = reader.read_wave(line["spatial_counts"], pad["spatial_probability"])
    addresses = line["held_sharp_addresses"]
    assert (
        sum(addresses) == meter.SHOTS
        and min(addresses) >= 0
        and sum(addresses[:-3]) > 0
    )
    endpoints = [
        meter.interval(addresses[c], sum(addresses[:-3]), pad["spatial_probability"])
        for c in (0, -4)
    ]
    return {"q": q, "frequency": frequency, "terminal_wall_probabilities": endpoints}


def difference_probe(held, first, bench, sine_weight):
    """Compare the two frequencies after allowing a common free offset."""
    j_range = bench["exchange_interval"]
    base = interval_of(
        2 * j * (cos(s) - cos(t)) for j, s, t in product(j_range, first, held)
    )
    harmonic = interval_of(
        2 * t * (cos(2 * s) - cos(2 * q))
        for s, q, t in product(first, held, sine_weight)
    )
    return [base[0] + harmonic[0], base[1] + harmonic[1]]


def analyze(n, records, bench, native_bounds):
    first, second, rest, curvature = native_coefficients(bench)
    clock = bench["clock"]["phase_frequency_interval"]
    cost = bench["unlike_interval"]
    exchange = bench["exchange_interval"]
    decoded = [read_line(line, bench) for line in records["lines"]]
    assert len(decoded) == n + 1
    assert all(
        a["q"][1] < b["q"][0] and a["frequency"][1] < b["frequency"][0]
        for a, b in zip(decoded[:-1], decoded[1:], strict=True)
    )
    assert decoded[2]["q"][1] <= 0.5 < decoded[3]["q"][0]
    first_q, first_freq = decoded[0]["q"], decoded[0]["frequency"]
    offset0 = shift_record(native_bounds[0], clock)
    for i, result in enumerate(decoded):
        q, frequency = result["q"], result["frequency"]
        bare = interval_of(c - 2 * j * cos(t) for c, j, t in product(cost, exchange, q))
        square_shell = interval_of(
            sqrt(m**2 + 2 * m * a * t**2) for m, a, t in product(rest, curvature, q)
        )
        # Only low-wave lines have the separately certified finite-source shift.
        result["bare_cosine_frequency"] = bare
        result["bare_cosine_disjoint"] = not meets(frequency, bare)
        result["unadjusted_native_kg_frequency"] = square_shell
        result["unadjusted_native_kg_disjoint"] = not meets(frequency, square_shell)
        if i < len(native_bounds):
            shift = shift_record(native_bounds[i], clock)
            bulk = interval_of(
                c - 2 * j * cos(t) + v + 2 * w * (1 - cos(2 * t))
                for c, j, v, w, t in product(cost, exchange, first, second, q)
            )
            correct = [bulk[0] + shift[0], bulk[1] + shift[1]]
            result["certified_native_frequency"] = correct
            result["certified_native_disjoint"] = not meets(frequency, correct)
            if i:
                difference = delta(frequency, first_freq)
                shape = difference_probe(q, first_q, bench, second)
                ends = delta(shift, offset0)
                prediction = [shape[0] + ends[0], shape[1] + ends[1]]
                result["observed_difference_from_first"] = difference
                result["native_difference_from_first"] = prediction
                result["native_difference_disjoint"] = not meets(difference, prediction)
    return decoded


def read_motion(data):
    results = []
    for appointment in data["waits"]:
        banks = appointment["signs"]
        values = []
        for row in banks:
            counts = row["counts"]
            assert len(counts) == 2 and min(counts) >= 0 and sum(counts) == meter.SHOTS
            values.append(
                meter.interval(counts[0], meter.SHOTS, row["probability_allowance"])
            )
        results.append({"wait": appointment["wait"], "signed_contrast": delta(*values)})
    assert [x["wait"] for x in results] == [0, 1, 2, 4]
    return results


def required_outcomes(role, decoded, motion_read):
    considered = decoded[:3]
    changed = role == "wall_count_held"
    assert all(line["certified_native_disjoint"] == changed for line in considered)
    assert all(line["bare_cosine_disjoint"] != changed for line in considered)
    assert any(line["unadjusted_native_kg_disjoint"] for line in decoded[3:])
    assert motion_read[-1]["signed_contrast"][0] > (0.10 if changed else 0)
    if changed:
        assert all(line["native_difference_disjoint"] for line in considered[1:])


def input_hashes():
    return {ref.name: sha256(ref.read_bytes()).hexdigest() for ref in SOURCE_INPUTS}


def acquire(bench, certificate):
    check_changed_law()
    rng = np.random.default_rng(SEED)
    output, arrays = [], {}
    for n in reader.LENGTHS:
        for name, build in (
            ("native", raw_native),
            ("wall_count_held", mobile_release),
        ):
            law = build(n)
            raw, scouts = raw_lines(n, law, rng)
            raw_motion = motion(n, law, rng)
            decoded = analyze(n, raw, bench, low_adjustments(certificate, n))
            motion_read = read_motion(raw_motion)
            required_outcomes(name, decoded, motion_read)
            arrays[f"{name}_{n}"] = scouts
            output.append(
                {
                    "dimers": n,
                    "release": name,
                    "route": list(native.geometry(n)[0]),
                    "complete_banks": raw,
                    "decoded": decoded,
                    "motion_complete_banks": raw_motion,
                    "motion_decoded": motion_read,
                }
            )
    return {
        "scope": "Local synthetic count banks from the finite native and matched mobile releases",
        "seed": SEED,
        "bound_sources": input_hashes(),
        "terminal_originals": meter.SHOTS,
        "scout_originals": meter.SCAN_SHOTS,
        "arms": output,
    }, arrays


def replay(archive, scouts, bench, certificate):
    reader.check_contact_bench(bench)
    check_changed_law()
    assert archive["bound_sources"] == input_hashes()
    assert archive["terminal_originals"] == meter.SHOTS
    assert archive["scout_originals"] == meter.SCAN_SHOTS
    roles = ("native", "wall_count_held")
    keys = [(n, role) for n, role in product(reader.LENGTHS, roles)]
    assert set(scouts) == {f"{role}_{n}" for n, role in keys}
    for (n, role), specimen in zip(keys, archive["arms"], strict=True):
        assert (specimen["dimers"], specimen["release"]) == (n, role)
        assert specimen["route"] == list(native.geometry(n)[0])
        raw = specimen["complete_banks"]
        peaks = reader.select_scout_lines(scouts[f"{role}_{n}"])
        np.testing.assert_allclose(
            peaks, [r["scout_frequency"] for r in raw["lines"]], rtol=0, atol=2e-12
        )
        decoded = analyze(n, raw, bench, low_adjustments(certificate, n))
        result = read_motion(specimen["motion_complete_banks"])
        required_outcomes(role, decoded, result)
        for new, old in zip(decoded, specimen["decoded"], strict=True):
            assert new.keys() == old.keys()
            for key, bounds in new.items():
                np.testing.assert_allclose(bounds, old[key], rtol=0, atol=2e-11)
        np.testing.assert_allclose(
            [item["signed_contrast"] for item in result],
            [item["signed_contrast"] for item in specimen["motion_decoded"]],
            rtol=0,
            atol=2e-11,
        )
        print(
            n,
            role,
            "band lines",
            len(decoded),
            "native low misses",
            sum(x["certified_native_disjoint"] for x in decoded[:3]),
            "held frequency-shape misses",
            sum(x["native_difference_disjoint"] for x in decoded[1:3]),
            "outside-window KG misses",
            sum(x["unadjusted_native_kg_disjoint"] for x in decoded[3:]),
            "remote",
            result[-1]["signed_contrast"],
            flush=True,
        )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, help="Write fresh local count banks")
    args = p.parse_args()
    bench = json.loads((HERE / "long_wave.json").read_text())["bench"]
    certificate = json.loads((HERE / "length_bound.json").read_text())
    if args.output:
        args.output.mkdir()
        data, scouts = acquire(bench, certificate)
        (args.output / "mobile_control.json").write_text(
            json.dumps(data, indent=2) + "\n"
        )
        np.savez_compressed(args.output / "mobile_control_scout.npz", **scouts)
    else:
        data = json.loads((HERE / "mobile_control.json").read_text())
        with np.load(HERE / "mobile_control_scout.npz", allow_pickle=False) as scouts:
            replay(data, scouts, bench, certificate)


if __name__ == "__main__":
    main()
