"""Compare joint release records on two-sweep native clock products."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import reference
from ...gravity_geometry.row26_stationarity.native_refresh_work import __main__ as center
from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_11.held_daughter_order import extract as held
from ...row_11.native_face_census.measure import faces
from ..current_coincidence import coherent_arrival as face
from ..independent_native_gap_pairs import __main__ as previous

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
SIM = center.formation
SEEDS = (2830109, 2830117)
CLOCK_SHOTS = 2**43
RELEASE_SHOTS = 2**24
EPS = 5e-11
RUNG_WORDS = tuple(product((1, 2), repeat=3))
LOCAL_VISITS = 10


def read_phase(angle, rng):
    """Separate signed X/Y frequency readings with simultaneous phase error."""
    raw = [
        counts(rng, [(1 + harmonic) / 2, (1 - harmonic) / 2], CLOCK_SHOTS)
        for harmonic in (np.cos(angle), np.sin(angle))
    ]
    x, y = [float((c[0]-c[1]) / CLOCK_SHOTS) for c in raw]
    reading = float(np.arctan2(y, x))
    error = 4 * radius(CLOCK_SHOTS)
    assert abs(np.angle(np.exp(1j * (reading-angle)))) <= error
    return {
        "ramsey_counts": [c.tolist() for c in raw],
        "phase": [reading-error, reading+error],
    }


def phase_clock(rng, angle, visit_scale=1.0):
    one = read_phase(angle, rng)
    ten = read_phase(angle * LOCAL_VISITS * visit_scale, rng)
    lo, hi = one["phase"]
    a, b = ten["phase"]
    supported = [a/hi, b/lo]
    assert supported[0] <= LOCAL_VISITS * visit_scale <= supported[1]
    return {"one": one, "block": ten, "visits": supported}


def one_sweep(tape, reverse, nshots):
    """Apply the physical sector turns in the recorded internal contact order."""
    transform = np.tile(np.eye(6, dtype=complex), (12, 1, 1))
    used = np.zeros(12, dtype=int)
    order = range(29, -1, -1) if reverse else range(30)
    for j in order:
        edge = SIM.mv.LABELLING[j]
        turn = sum(reference.operators(*edge, int(tape[j]), nshots))
        for p in edge:
            transform[p] = turn @ transform[p]
            used[p] += 1
    np.testing.assert_array_equal(used, np.full(12, LOCAL_VISITS // 2))
    return transform


def frame(block, sector):
    s = slice(3 * sector, 3 * (sector + 1))
    rotor = block[s, s]
    np.testing.assert_allclose(rotor.imag, 0, atol=EPS, rtol=0)
    np.testing.assert_allclose(rotor.conj().T @ rotor, np.eye(3), atol=EPS, rtol=0)
    values, modes = np.linalg.eig(rotor)
    angles = -np.angle(values)
    order = np.argsort(angles)
    gap = float(angles[order[2]])
    if min(gap, np.pi-gap) < 1e-9:
        return None, gap
    np.testing.assert_allclose(angles[order], [-gap, 0, gap], atol=EPS, rtol=0)
    np.testing.assert_allclose(modes[:, order].conj().T @ modes[:, order],
                               np.eye(3), atol=EPS, rtol=0)
    return modes[:, order], gap


def uncertainty(section, rises):
    return (
        sum(scale * bound[0 if scale >= 0 else 1] for bound, scale in zip(section, rises, strict=True)),
        sum(scale * bound[1 if scale >= 0 else 0] for bound, scale in zip(section, rises, strict=True)),
    )


def inspect_panel(transform, triangle, rngs, timings):
    phases = [frame(transform[p], sector)[1] for p, sector in zip(
        triangle, (1, 0, 0), strict=True
    )]
    station_records = []
    for rng, timing in zip(rngs, timings, strict=True):
        phase_banks = [read_phase(g, rng) for g in phases]
        normalized = []
        for measured, watch in zip(phase_banks, timing, strict=True):
            lo, hi = measured["phase"]
            a, b = watch["visits"]
            if not 0 < lo <= hi < np.pi:
                normalized.append(None)
            else:
                normalized.append([lo/b, hi/a])
        station_records.append({
            "phase_banks": phase_banks, "rate_enclosures": normalized
        })
    if any(None in x["rate_enclosures"] for x in station_records):
        return station_records, []
    joint = []
    for m, a, b in RUNG_WORDS:
        shifts = (-m, a, b)
        work = [uncertainty(book["rate_enclosures"], shifts) for book in station_records]
        sign = [1 if lo > 0 else -1 if hi < 0 else 0 for lo, hi in work]
        if sign[0] == sign[1] and sign[0] != 0:
            exact = float(np.dot(phases, shifts) / LOCAL_VISITS)
            assert all(lo-EPS <= exact <= hi+EPS for lo, hi in work)
            joint.append((shifts, exact, work))
    return station_records, joint


def center_records():
    audit, _, _ = center.archive_replay()
    document = json.loads(center.CENTER.read_bytes())
    row, = document["owners"]
    mark = int(row["sector_word"]).bit_length() - 1
    assert int(row["sector_word"]) == 1 << mark
    triangle = faces(mark)[0]
    tape = np.array([[int(x).bit_count() for x in r["sign_banks"]]
                     for r in row["history"]], dtype=int)
    daily = [one_sweep(t[:30], bool(i % 2), 8) for i, t in enumerate(tape)]
    sectors = (int(row["sector_word"]) >> np.arange(12)) & 1
    stock = np.where(sectors[:, None], SIM.Y, SIM.X).astype(complex)
    starts = []
    draw = SIM.wide_draws(202)
    owner = (int(row["owner"]),)
    for t, op in enumerate(daily):
        starts.append(stock.copy())
        stock = np.einsum("pij,pj->pi", op, stock)
        for slot, port, a, b in audit["gateway_replay_addresses"]:
            stock[port] = SIM.rotation(a, b, int(tape[t, 30+slot])) @ stock[port]
        detector = 1 - np.sum(abs(stock[:, [0, 3]])**2, axis=1)
        sensor = draw(t, SIM.READER, 0, owner, 24).reshape(2, 12)
        expected = [row["history"][t][name] for name in ("click_word_A", "click_word_B")]
        np.testing.assert_array_equal((sensor < detector) @ (1 << np.arange(12)), expected)
    return triangle, tape, daily, starts, audit


def usb_panels(usb):
    sealed = json.loads(gzip.decompress(previous.USB.read_bytes()))
    if usb:
        assert sealed == held.acquire(usb)
    output = {}
    for level, groups in sealed["levels"].items():
        panels = {}
        for group in groups:
            for donor in group["donors"]:
                files = donor["cell_bytes_hex"]
                first, second = (bytes.fromhex(files[name]) for name in ("internal", "internal2"))
                word = int.from_bytes(first[:2], "little") & 4095
                port = word.bit_length() - 1
                assert word == 1 << port
                word1 = int.from_bytes(first[2:6], "little")
                word2 = int.from_bytes(second[:4], "little")
                a, b = ([t >> j & 1 for j in range(30)] for t in (word1, word2))
                panels[str(donor["cell"])] = (
                    one_sweep(b, True, 1) @ one_sweep(a, False, 1), faces(port)[0]
                )
        output[level] = panels
    return output


def timing_control(tick, rngs, rates, ratios, shifts):
    matched = float((shifts[1]*rates[1] + shifts[2]*rates[2]) / (-shifts[0]*rates[0]))
    report = []
    for rng, watches in zip(rngs, ratios, strict=True):
        altered = [phase_clock(rng, tick, matched) for _ in (1, 2)]
        nominal = watches[1:]
        separated = [
            max(aa["visits"][0] - nn["visits"][1], nn["visits"][0] - aa["visits"][1])
            for aa, nn in zip(altered, nominal, strict=True)
        ]
        assert min(separated) > 0
        report.append({"altered_clear_clocks": altered, "separation_in_local_visits": separated})
    return {"planted_clear_timing_factor": matched, "banks": report}


def release_day(t, tape, stocks, triangle, transform, clocks, rngs):
    rotor = frame(transform[triangle[0]], 1)[0]
    meters = []
    for port in triangle:
        clear, _ = frame(transform[port], 0)
        if clear is None:
            raise ArithmeticError("Unresolved extra clear channel at the final address")
        basis = np.zeros((6,6), dtype=complex)
        basis[:3, :3], basis[3:, 3:] = clear, rotor
        meters.append(basis)
    vectors = [basis[:, j] for basis, j in zip(meters, (5, 0, 0), strict=True)]
    admitted = float(np.prod([abs(np.vdot(v, stocks[t][p]))**2
                              for v, p in zip(vectors, triangle, strict=True)]))
    assert 0 < admitted < 1
    start = np.einsum("i,j,k->ijk", *vectors)
    native = []
    for i, j in face.PAIRS:
        edge = tuple(sorted((triangle[i],triangle[j])))
        native.append(SIM.rotation(*edge, int(tape[t, SIM.mv.LABELLING.index(edge)])))
    offered = {(i, s): a if s < 0 else np.eye(6)
               for i, a in enumerate(native) for s in (-1, 1)}
    previous.meter_proof(start, offered, meters)
    parked = {key: np.eye(6) for key in offered}
    result = {}
    for arm, booking in (("retained", offered), ("parked", parked), ("ordinary", offered)):
        law = {}
        for signs in ((0,0,0),) if arm == "ordinary" else face.WORDS:
            if arm == "ordinary":
                output = start
                for pair, turn in zip(face.PAIRS, native, strict=True):
                    output = face.turn(output, pair, turn)
            else:
                output, = face.run_word(start, signs, booking, "coherent")
            spectrum = abs(previous.received_wave(output, meters))**2
            for levels in np.ndindex(6,6,6):
                weight = spectrum[levels]
                if weight < 1e-22:
                    continue
                occupied, = [i for i, x in enumerate(levels) if x >= 3]
                marked_change = levels[occupied] % 3 - 2
                clears = tuple(x if x < 3 else 0 for x in levels)
                law[signs, levels, int(occupied == 2), (marked_change, *clears)] = weight*admitted
        keys = sorted(law)
        p = [1-admitted, *[law[k] for k in keys]]
        recorded = [counts(rng, p, RELEASE_SHOTS).tolist() for rng in rngs]
        joined = []
        for j, word in enumerate(keys,1):
            _, _, current, shifts = word
            if current and shifts[0] < 0 and shifts[1] > 0 and shifts[2] > 0:
                bounds = [uncertainty(b["rate_enclosures"], shifts[:3]) for b in clocks]
                assert all(low > 0 or high < 0 for low, high in bounds)
                joined.append((j, bounds))
        if arm != "retained":
            assert not joined
        result[arm] = {
            "phase_and_energy_words": keys,
            "draws_first_refusal_then_words": recorded,
            "observed_joined": [sum(bank[j] for j, _ in joined) for bank in recorded],
            "joined_work_bands": joined,
            "predicted_joined": float(sum(p[j] for j, _ in joined)),
        }
    assert result["retained"]["joined_work_bands"]
    return {"sweep": t+1, "face": triangle, "admission": admitted, "arms": result,
            "work_and_crossing_calibration": previous.commission_displacements()}


def acquire(usb):
    angle = previous.rotation_basis(0, 1, 1, 1)[0]
    tick = float(np.angle(angle[0] * angle[1].conjugate()))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    timing = [[phase_clock(rng, tick) for _ in range(3)] for rng in rngs]
    assert all(all(w["visits"][0] < LOCAL_VISITS < w["visits"][1] for w in armed) for armed in timing)
    triangle, tape, daily, stocks, audit = center_records()
    products = [b @ a for a, b in zip(daily[:-1], daily[1:], strict=True)]
    centre = {str(i+1): (op, triangle) for i, op in enumerate(products)}
    results = {}
    best = None
    for label, group in (("centre", centre), *usb_panels(usb).items()):
        supported = 0
        resolved = 0
        rows = {}
        for site, (op, ports) in group.items():
            data, confirmed = inspect_panel(op, ports, rngs, timing)
            supported += len(confirmed)
            resolved += int(not any(None in r["rate_enclosures"] for r in data))
            rows[site] = {"triangle": ports, "clocks": data,
                          "separated": [list(shifts) for shifts, _, _ in confirmed]}
            if label == "centre":
                for shifts, exact, bands in confirmed:
                    order = (abs(exact), int(site), shifts)
                    if best is None or order < best[0]:
                        best = (order, bands)
        results[label] = {
            "windows": len(group),
            "three_resolved_clock_spectra": resolved,
            "unresolved_three_clock_windows": len(group)-resolved,
            "independently_separated": supported,
            "timing_matched_overlap": resolved * len(RUNG_WORDS)-supported,
            "windows_by_address": rows,
        }
    assert best is not None
    (difference, date, shifts), margin = best
    op = products[date-1]
    phases=[frame(op[p], s)[1] / LOCAL_VISITS for p, s in zip(triangle, (1,0,0), strict=True)]
    chosen = results["centre"]["windows_by_address"][str(date)]["clocks"]
    false_match = timing_control(tick, rngs, phases, timing, shifts)
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "source": audit,
        "usb_enrollment_sha256": digest(previous.USB),
        "clock_trials": CLOCK_SHOTS,
        "release_trials": RELEASE_SHOTS,
        "timing_banks_marked_then_both_clear": timing,
        "compared": results,
        "closest_centre_pair": {"first_sweep":date, "signed_rung_changes": shifts,
                                "absolute_mismatch_per_visit":difference, "work_intervals":margin,
                                "rates_per_booked_visit": phases,
                                "false_timing_resonance": false_match},
        "joined_release": release_day(date-1, tape, stocks, triangle, op, chosen, rngs),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", type=Path)
    opts = parser.parse_args()
    payload = (json.dumps(acquire(opts.archive), sort_keys=True, separators=(",", ":"))+"\n").encode()
    if opts.write:
        OUT.write_bytes(gzip.compress(payload, mtime=0))
    elif payload != gzip.decompress(OUT.read_bytes()):
        raise SystemExit("The archive block-clock receipt differs")
    print("Verified the matched-clock two-clear comparison and signed same-release work.")


if __name__ == "__main__":
    main()
