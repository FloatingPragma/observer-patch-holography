"""Compare two native single-seam gaps with a signed marked daughter record."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
from itertools import combinations_with_replacement, product
import json
from math import isqrt
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_11.held_daughter_order import extract as held
from ...row_11.large_slice.lepton_search import spectator_work_meter as source
from ...row_11.native_face_census.measure import faces
from ..current_coincidence import coherent_arrival as face

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
USB = held.HERE / "sources.json.gz"
FAMILIES = ("same", "incident", "separated")
SEEDS = (2737073, 2737093)
CLOCK_STARTS = 2**34
SHOT_STARTS = 2**24
SQRT_SCALE = 10**24
EPS = 4e-12
NATIVE = set(sim.mv.LABELLING)


def family(p, q):
    if p == q:
        return "same"
    if tuple(sorted((p, q))) in NATIVE:
        return "incident"
    v = sim.mv.port_vectors()[0]
    return "opposite" if np.array_equal(v[p], -v[q]) else "separated"


def sqrt_bounds(low, high):
    a = isqrt(int(low * SQRT_SCALE**2))
    b = isqrt(int(high * SQRT_SCALE**2)) + 1
    return Fraction(a, SQRT_SCALE), Fraction(b, SQRT_SCALE)


def analytic_gap(kind, sector, negatives):
    """Rational enclosure for the turn angle divided by theta."""
    lower, upper = sqrt_bounds(Fraction(5), Fraction(5))
    phi = ((1 + lower) / 2, (1 + upper) / 2)
    if sector:
        phi = ((1 - upper) / 2, (1 - lower) / 2)
    k2 = Fraction(min(4, negatives), 2)
    a = k2 / 4
    b = k2**2 / 16
    if kind == "opposite":
        return Fraction(0), Fraction(0)
    if kind == "same":
        square = tuple(a * (x + 2) for x in phi)
    elif kind == "incident":
        square = tuple((a + b) * (1 + x) for x in phi)
    else:
        square = tuple(a + b * (1 + x) for x in phi)
    return sqrt_bounds(*square)


def rotation_basis(p, q, count, sector):
    k = 3 * sector
    block = sim.rotation(p, q, count)[k:k+3, k:k+3]
    values, columns = np.linalg.eig(block)
    order = np.argsort(-np.angle(values))
    return values[order], columns[:, order]


def calibration(reference, sector, count):
    """Observe X and Y for independently repeated adjacent-rung phase reads."""
    values, basis = rotation_basis(*reference, count, sector)
    np.testing.assert_allclose(basis.conj().T @ basis, np.eye(3), atol=EPS, rtol=0)
    phase = values[0] * values[1].conjugate()
    gap = float(np.angle(phase))
    assert gap > 0
    banks = []
    for seed in SEEDS:
        rng = np.random.default_rng([seed, *reference, sector, count])
        p = [(1 + x) / 2 for x in (phase.real, phase.imag)]
        raw = [counts(rng, [value, 1 - value], CLOCK_STARTS) for value in p]
        x, y = [float((bank[0] - bank[1]) / CLOCK_STARTS) for bank in raw]
        estimate = float(np.arctan2(y, x))
        pad = 4 * radius(CLOCK_STARTS)
        assert abs(estimate - gap) <= pad
        banks.append({"signed_quadratures": [a.tolist() for a in raw],
                      "gap": [estimate - pad, estimate + pad]})
    return banks


def certify_pairs():
    v, conjugate = sim.mv.port_vectors()
    representatives = {}
    for p, q in product(range(12), repeat=2):
        kind = family(p, q)
        representatives.setdefault(kind, (p, q))
        for sector, coordinate in enumerate((v, conjugate)):
            phi = (1 + (-1 if sector else 1) * np.sqrt(5)) / 2
            dotted = {
                "same": 2 + phi,
                "incident": phi,
                "separated": -phi,
                "opposite": -2 - phi,
            }
            assert abs(coordinate[p] @ coordinate[q] - dotted[kind]) < EPS
            for n in range(9):
                lo, hi = analytic_gap(kind, sector, n)
                values, _ = rotation_basis(p, q, n, sector)
                observed = max(np.angle(values)) / sim.mv.THETA
                assert float(lo) - EPS <= observed <= float(hi) + EPS
    entries = tuple(product(FAMILIES, range(1, 5), (1, 2)))
    bounds = [
        {entry: tuple(entry[2] * e for e in analytic_gap(entry[0], sector, entry[1]))
         for entry in entries}
        for sector in (0, 1)
    ]
    calibrated = [
        {(kind, n): calibration(representatives[kind], sector, n)
         for kind, n in product(FAMILIES, range(1, 5))}
        for sector in (0, 1)
    ]
    pairs = list(combinations_with_replacement(entries, 2))
    margins = []
    station_margins = [float("inf"), float("inf")]
    required_sign = set()
    for m, (a, b) in product(entries, pairs):
        ma, mb = bounds[1][m]
        ca, cb = bounds[0][a]
        da, db = bounds[0][b]
        difference = (ca + da - mb, cb + db - ma)
        margin = max(difference[0], -difference[1])
        assert margin > 0
        margins.append((margin, m, a, b))
        required_sign.add("debit" if difference[0] > 0 else "return")
        for i in range(2):
            a_interval = np.array(calibrated[0][a[:2]][i]["gap"]) * a[2]
            b_interval = np.array(calibrated[0][b[:2]][i]["gap"]) * b[2]
            m_interval = np.array(calibrated[1][m[:2]][i]["gap"]) * m[2]
            low, high = a_interval + b_interval - m_interval[::-1]
            separated = max(low, -high)
            assert separated > 0
            station_margins[i] = min(station_margins[i], float(separated))
    assert required_sign == {"debit", "return"}
    margin, m, a, b = min(margins)
    return {
        "closest_clocks_marked_then_clear": (m, a, b),
        "analytic_separation_in_turn_units": float(margin) * sim.mv.THETA,
        "independent_minimum_separations": station_margins,
        "indexed_comparisons": len(margins),
        "representatives": representatives,
        "clocks": {
            f"{s}/{kind}/{n}": calibrated[s][kind, n]
            for s, kind, n in product((0, 1), FAMILIES, range(1, 5))
        },
    }


def authenticate(usb):
    deposited = json.loads(gzip.decompress(USB.read_bytes()))
    if usb:
        assert deposited == held.acquire(usb)
    records = {}
    for level, groups in deposited["levels"].items():
        viewed = Counter()
        for group in groups:
            for donor in group["donors"]:
                for field in ("external", "external2"):
                    words = bytes.fromhex(donor["cell_bytes_hex"][field])
                    for peer, word in zip(donor["peers"], words, strict=True):
                        kind = family(peer["port"], peer["peer_port"])
                        count = min(4, 2 * (word & 15).bit_count())
                        viewed[f"{kind}/{count}"] += 1
        records[level] = dict(sorted(viewed.items()))
    _, sectors, stocks, capture_sha = source.enrolled()
    document = json.loads(source.lab.RECEIPT.read_bytes())["capture"]
    assert int(sectors[0]) == 1 << source.lab.PORTS[0]
    root_port = int(sectors[0]).bit_length() - 1
    triangle = faces(root_port)[0]
    words = {}
    for sweep in (2, 1000):
        tape = np.frombuffer(bytes.fromhex(document[f"sign{sweep}"]), "u1").reshape(2, 33)
        words[sweep] = [int(tape[0, sim.mv.LABELLING.index(
            tuple(sorted((triangle[a], triangle[b]))))]) for a, b in face.PAIRS]
    return triangle, stocks[0, list(triangle)], words, {
        "signed_native_gateway_family_counts": records,
        "usb_enrollment_sha256": digest(USB),
        "level202_two_owner_archive_sha256": capture_sha,
        "level202_source_row": source.lab.ROWS[0],
        "local_face_ports": triangle,
        "saved_book_words": words,
    }


def sector_basis(catalogue, group, sector):
    kind, n, _ = group
    _, basis = rotation_basis(*catalogue["representatives"][kind], n, sector)
    return basis


def received_wave(tensor, bases):
    for j, basis in enumerate(bases):
        tensor = np.moveaxis(np.tensordot(basis.conj().T, tensor, axes=(1, j)), 0, j)
    return tensor


def meter_proof(start, offered, bases):
    """Check telescoping of the commissioned location and line registers."""
    initial = received_wave(start, bases)
    assert abs(initial[5, 0, 0]) > 1-EPS
    sites = np.indices((6, 6, 6))
    marked = sites >= 3
    rungs = sites % 3
    meter_levels = [(rungs * marked).sum(axis=0), *(rungs * ~marked), marked[2]]
    for levels in meter_levels:
        phase = np.exp(2j * np.pi * levels / 7)
        before = np.conj(phase[5, 0, 0])
        for sign in face.WORDS:
            raw = start
            metered = start
            for tick, (pair, s) in enumerate(zip(face.PAIRS, sign, strict=True)):
                matrix = offered[tick, s]
                raw = face.turn((raw + s * raw.swapaxes(*pair)) / 2, pair, matrix)
                if tick:
                    state = received_wave(metered, bases) * phase
                    metered = received_wave(state, [x.conj().T for x in bases])
                next_state = face.turn((metered + s * metered.swapaxes(*pair)) / 2, pair, matrix)
                spectrum = received_wave(next_state, bases) / phase
                if tick == 0:
                    spectrum *= phase[5, 0, 0]
                metered = received_wave(spectrum, [x.conj().T for x in bases])
            forecast = received_wave(raw, bases) / phase / before
            np.testing.assert_allclose(received_wave(metered, bases), forecast, atol=EPS, rtol=0)


def commission_displacements():
    counts = {}
    bin_count = 7
    labels = np.arange(bin_count)
    for delta in range(-2, 3):
        phase = np.exp(2j * np.pi * delta * labels / bin_count) / np.sqrt(bin_count)
        read = abs(np.fft.fft(phase, norm="ortho"))**2
        np.testing.assert_allclose(read, np.eye(bin_count)[delta % bin_count], atol=EPS, rtol=0)
        counts[delta] = np.round(read, 14).tolist()
    return counts


def receive(catalogue, usb):
    triangle, archived, banks, note = authenticate(usb)
    m, a, b = catalogue["closest_clocks_marked_then_clear"]
    mark = sector_basis(catalogue, m, 1)
    bases = []
    for group in (a, b, b):
        basis = np.zeros((6, 6), dtype=complex)
        basis[:3, :3] = sector_basis(catalogue, group, 0)
        basis[3:, 3:] = mark
        bases.append(basis)
    axes = (5, 0, 0)
    admission = float(np.prod([
        abs(b[:, index].conj() @ np.pad(w, (3, 0) if slot == 0 else (0, 3)))**2
        for slot, (b, index, w) in enumerate(zip(bases, axes, archived, strict=True))
    ]))
    assert 0 < admission < 1
    start = np.einsum("i,j,k->ijk", *(p[:, j] for p, j in zip(bases, axes, strict=True)))
    arms = {}
    for sweep, book in banks.items():
        native = [
            sim.rotation(triangle[i], triangle[j], byte.bit_count())
            for (i, j), byte in zip(face.PAIRS, book, strict=True)
        ]
        active = {(i, sign): turn if sign < 0 else np.eye(6)
                  for i, turn in enumerate(native) for sign in (1, -1)}
        parked = {key: np.eye(6) for key in active}
        meter_proof(start, active, bases)
        for tag, turns in (("retained", active), ("parked", parked), ("ordinary", active)):
            law = {}
            sign_words = [(0, 0, 0)] if tag == "ordinary" else face.WORDS
            for sign in sign_words:
                if tag == "ordinary":
                    final = start
                    for pair, turn in zip(face.PAIRS, native, strict=True):
                        final = face.turn(final, pair, turn)
                else:
                    final, = face.run_word(start, sign, turns, "coherent")
                projected = abs(received_wave(final, bases))**2
                for labels in np.ndindex(6, 6, 6):
                    weight = float(projected[labels])
                    if weight <= 1e-23:
                        continue
                    locations = [i for i, x in enumerate(labels) if x >= 3]
                    location, = locations
                    m_index = labels[location] % 3
                    clear = tuple(x if x < 3 else 0 for x in labels)
                    crossing = int(location == 2)
                    displacement = (m_index - 2, *clear)
                    law[sign, labels, crossing, displacement] = admission * weight
            assert abs(sum(law.values()) - admission) < EPS
            words = sorted(law)
            p = [1 - admission, *[law[k] for k in words]]
            hit = [False, *[w[2] == 1 and w[3][0] < 0 and w[3][1] > 0 and w[3][2] > 0 for w in words]]
            measured = [counts(np.random.default_rng([seed, sweep, len(arms)]), p, SHOT_STARTS)
                        for seed in SEEDS]
            joint = sum(p0 for p0, event in zip(p, hit, strict=True) if event)
            if tag != "retained":
                assert joint == 0
            work_bounds = []
            for word, event in zip(words, hit[1:], strict=True):
                if not event:
                    continue
                displacement = word[3][:3]
                for station in range(2):
                    clock_bands = [
                        np.array(catalogue["clocks"][f"{sector}/{kind}/{n}"][station]["gap"])
                        for sector, (kind, n, _) in zip((1, 0, 0), (m, a, b), strict=True)
                    ]
                    work = sum(
                        change * (band if change >= 0 else band[::-1])
                        for change, band in zip(displacement, clock_bands, strict=True)
                    )
                    assert work[0] > 0 or work[1] < 0
                    work_bounds.append(work.tolist())
            arms[f"{sweep}/{tag}"] = {
                "withdrawals_before_herald": 1-admission,
                "words": words,
                "probabilities_refusal_first": np.round(p, 14).tolist(),
                "fresh_draws": [bank.tolist() for bank in measured],
                "signed_daughter_with_two": round(joint, 14),
                "joint_draws": [int(bank[hit].sum()) for bank in measured],
                "work_enclosure_on_joint": (
                    [min(x[0] for x in work_bounds), max(x[1] for x in work_bounds)]
                    if work_bounds else None
                ),
                "smallest_absolute_work_lower_bound": (
                    min(max(x[0], -x[1]) for x in work_bounds) if work_bounds else None
                ),
            }
    assert any(row["signed_daughter_with_two"] > 0 for row in arms.values())
    return {**note, "books": arms, "herald_weight": admission,
            "rung_pointer_order": ["marked_net", "first_clear", "second_clear", "third_clear"],
            "independent_signed_pointer_calibration": commission_displacements()}


def acquire(usb):
    catalogue = certify_pairs()
    event = receive(catalogue, usb)
    return {"design_sha256": digest(HERE / "DESIGN.md"),
            "clock_starts": CLOCK_STARTS, "release_starts": SHOT_STARTS,
            "clock_catalogue": catalogue, "joined_release": event}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    result = acquire(args.archive)
    raw = (json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if args.write:
        OUT.write_bytes(gzip.compress(raw, mtime=0))
    elif raw != gzip.decompress(OUT.read_bytes()):
        raise SystemExit("The independent clock and signed-daughter receipt differs")
    print("Verified all two-clear gap comparisons and the same-release work records.")


if __name__ == "__main__":
    main()
