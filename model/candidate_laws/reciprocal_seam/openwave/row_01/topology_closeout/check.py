"""Exact OW-01 premise audit; no candidate operations are changed."""

import argparse
from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import struct
import subprocess

from .... import RELEASE
from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...receipts import matches


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
OUT = HERE / "result.json"
INCIDENT = (-3, 0, 3)
VACANT, UPPER, LOWER, DOUBLE = 0, 4, 5, 6
LOAD = (0, 1, 1, 1, 1, 1, 2)
PURE_Y = (0, 1, 1, 1, -F(3, 2), -F(3, 2), -3)
OFF = F(3, 2)  # in thirds of e per load, a comparison parameter rather than a fitted input
SHIFTED = tuple(q + OFF * n for q, n in zip(CHARGE_THIRDS, LOAD, strict=True))
RUN_DIGESTS = {
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level2": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
}


def digest(data):
    return sha256(data).hexdigest()


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def matrix():
    edges = [(0, 1)]
    for op, a, b, f in product(("repair", "exchange", "withhold"), range(7), range(7), INCIDENT):
        terms = {
            "repair": lambda: repair_terms(a, b, f),
            "exchange": lambda: (swap_term(a, b, f),),
            # Withholding does not stage material. Quiet repair supplies the unchanged ledger word.
            "withhold": lambda: (replace(repair_terms(UPPER, UPPER, f)[0], left=a, right=b),),
        }[op]()
        for n, term in enumerate(terms):
            field = ElectricField(edges, {(0, 1): f})
            field.apply_term(0, 1, term)
            require(field.read(1, 0) == -field.read(0, 1), "Nonreciprocal native reading")
            require(term.flux - f == CHARGE_THIRDS[term.left] - CHARGE_THIRDS[a], "Charge table does not replay")
            coin, collar = term.collar if term.collar is not None else (None, None)
            yield [op, a, b, f, n, term.left, term.right, int(2 * term.amplitude), coin, collar, int(field.read(0, 1))]


def countermodel(q):
    """Reprice only the electric records of the same material branches; this is not the pinned law."""
    edges = [(0, 1), (1, 7), (7, 0)]
    cuts = ([0], [1], [0, 1], [7])
    initial = (q[DOUBLE], q[VACANT], -q[DOUBLE] - q[VACANT])
    measured = Counter()
    collars = {UPPER: Counter(), LOWER: Counter()}
    for t in repair_terms(DOUBLE, VACANT):
        f = ElectricField(edges, {(0, 7): initial[0], (1, 7): initial[1]}, faces=[(0, 1, 7)])
        expected = (q[t.left], q[t.right], initial[2])
        dq = q[t.left] - q[DOUBLE]
        require(dq == q[VACANT] - q[t.right], "Charge conservation failed in matched control")
        f.apply_term(0, 1, replace(t, flux=dq))
        first_cut = tuple(f.enclosed(region) for region in cuts)
        require(first_cut == (expected[0], expected[1], expected[0] + expected[1], expected[2]), "Gauss cut failed")
        for _ in range(3):
            f.step(F(1, 3))
            require(tuple(f.enclosed(region) for region in cuts) == first_cut, "Face step changed closed cut")
        measured[(first_cut[0], first_cut[1], dq)] += F(t.amplitude) ** 2
        collars[t.left][t.collar] += F(t.amplitude) ** 2
    require(collars[UPPER] == collars[LOWER], "Collar identifies the weak charge branch")
    result = [{"cuts_e": [str(F(a, 3)), str(F(b, 3))], "donor_current_thirds": str(dq), "probability": str(p)}
              for (a, b, dq), p in sorted(measured.items())]
    return {"results": result, "exterior_reference_thirds": str(initial[2]),
            "collar_both_arms_conditional": {str(coin): str(2 * p) for (coin, _), p in collars[UPPER].items()}}


def kickback(shift, sign, words=8):
    """Commissioned probe on a finite window of the translating (not cyclic) flux basis."""
    require(sign in (-1, 1), "Exact probe phase must be 0 or π")
    overlap = F(sum(sign ** abs(j) * sign ** abs(j - shift) for j in range(words) if 0 <= j - shift < words), words)
    require(overlap == F(max(0, words - abs(shift)), words) * sign ** abs(shift), "Translation overlap differs")
    return bright(1, 1, overlap)


def bright(parked, route, overlap):
    """One balanced recombination of two real-amplitude arms."""
    return (parked ** 2 + route ** 2 + 2 * parked * route * overlap) / F(4)


def manifest(name, expected_release, archive):
    expected = RUN_DIGESTS[name]
    if archive is not None:
        native = (archive / name / "manifest.json").read_bytes()
        require(digest(native) == expected and json.loads(native)["release"] == expected_release, "Mounted manifest differs")
    return expected


def raw_birth(archive, birth):
    root = archive / "level202-r3000" / "material"

    def read(filename, width, row):
        with (root / filename).open("rb") as fd:
            fd.seek(width * row)
            raw = fd.read(width)
        require(len(raw) == width, f"Truncated row of {filename}")
        return raw

    for i in (0, 1):
        row = birth["archive_rows"][i]
        slot = birth["slots"][i]
        require(struct.unpack("<Q", read("keys.u64", 8, row))[0] == birth["endpoints"][i], "Key differs")
        require(struct.unpack("8b", read("electric.i8", 8, row)) == tuple(birth["electrics"][i]), "Electric row differs")
        require(struct.unpack("<3I", read("neighbors.u32", 12, row))[slot] == birth["archive_rows"][1-i], "Neighbour differs")
        require(read("reverse.u8", 3, row)[slot] == birth["slots"][1-i], "Reciprocal slot differs")
        material = read("rows.u8", 48, row)
        require(material[4+slot] == birth["receipts"][i], "Material receipt differs")
        require(struct.unpack_from("<3H", material, 8)[slot] == birth["rank"], "Service rank differs")


def evaluate(collider, archive):
    block = json.loads(subprocess.check_output(("node", str(HERE / "collider.mjs"), str(collider))))
    terms = list(matrix())
    require(block.pop("matrix") == terms, "Independent Python and Collider exact comparison tables disagree")
    require(tuple(block.pop("charges")) == CHARGE_THIRDS, "Collider charge table differs")
    thin = {tuple(row[:3]) for row in terms}
    require(len(thin) == 147 and len(terms) == 459, "Material comparison coverage changed")
    require(all(sum(F(row[7], 2) ** 2 for row in terms if row[:4] == [*op, f]) == 1
                for op in thin for f in INCIDENT), "A branch weight does not close")
    require(all(row[10] - row[3] == CHARGE_THIRDS[row[5]] - CHARGE_THIRDS[row[1]] for row in terms),
            "Incident field steers a compiled material or transfer term")
    signatures = {}
    for op, a, b, f, n, x, y, amplitude, coin, collar, outward in terms:
        branch = (op, a, b, n)
        signature = (x, y, amplitude, coin, collar, outward - f)
        require(signatures.setdefault(branch, signature) == signature, "Incident field changed a native branch")
    shifted_same = Counter()
    for op, a, _, f, _, c, _, _, _, _, val in terms:
        if f == 0:
            shifted_same["seen"] += 1
            delta = SHIFTED[c] - SHIFTED[a] - val
            require(delta == OFF * (LOAD[c] - LOAD[a]), "Load shift residual is not exact")
            if delta != 0:
                shifted_same[op] += 1
    echoes = block.pop("loop")
    for row in echoes:
        s, k = row["stock"], row["k"]
        delta = CHARGE_THIRDS[UPPER] - CHARGE_THIRDS[s]
        require(row["changes"] == [delta] * 3 and row["circulation"] == [k + delta] * 3
                and row["round_trip_amplitude"] == 1, "Native circuit fails the amplitude and record-return test")
        require(SHIFTED[UPPER] - SHIFTED[s] == delta, "Equal-load circuit reads the common load shift")
    round_trip_bright = {bright(1, row["round_trip_amplitude"], 1) for row in echoes}
    planted_bright = {bright(1, -row["round_trip_amplitude"], 1) for row in echoes}
    require(round_trip_bright == {1} and planted_bright == {0}, "Readout did not recover the planted relative sign")
    native = countermodel(CHARGE_THIRDS)
    half = countermodel(PURE_Y)
    offset = countermodel(SHIFTED)
    require(native["results"] == [
        {"cuts_e": ["-1", "0"], "donor_current_thirds": "0", "probability": "1/2"},
        {"cuts_e": ["0", "-1"], "donor_current_thirds": "3", "probability": "1/2"}], "Native closed cuts changed")
    require(half["results"] == [{"cuts_e": ["-1/2", "-1/2"],
                                 "donor_current_thirds": "3/2", "probability": "1"}], "True half control failed")
    require(offset["results"] == [
        {"cuts_e": ["-1/2", "1/2"], "donor_current_thirds": "-3/2", "probability": "1/2"},
        {"cuts_e": ["1/2", "-1/2"], "donor_current_thirds": "3/2", "probability": "1/2"}], "Load shift control failed")
    for arm in (half, offset):
        require(arm["collar_both_arms_conditional"] == native["collar_both_arms_conditional"], "Collar distinguishes table")
    block["archive"]["manifest_sha256"] = manifest(block["archive"]["run"], RELEASE, archive)
    block["level2"]["manifest_sha256"] = manifest("level2", RELEASE, archive)
    if archive is not None:
        raw_birth(archive, block["archive"]["birth"])
        level2_readings = (archive / "level2" / "material" / "electric.i8").read_bytes()
        require(len(level2_readings) == 8 * 320, "Unexpected Level 2 scope")
        level2_manifest = json.loads((archive / "level2" / "manifest.json").read_bytes())
        require(digest(level2_readings) == level2_manifest["electric_sha256"], "Mounted Level 2 readings changed")
        count_rows = [struct.unpack("8b", level2_readings[i:i+8]) for i in range(0, len(level2_readings), 8)]
        totals = tuple(sum(row[col] for row in count_rows) for col in (5, 6))
        require(totals == tuple(sum(c[k] for c in block["level2"]["components"])
                                for k in ("initial", "settled")), "Mounted Level 2 charge totals differ")
    return {"schema": "reciprocal-seam.ow-01.topology-closeout.v1", "release": RELEASE,
            "disposition": "partial", **block,
            "compiled_census": {"ordered_columns": len(thin), "tested_sharp_incident_words_thirds": INCIDENT,
                                 "exact_readings_compared": len(terms), "readings_sha256": digest(json.dumps(terms, separators=(",", ":")).encode()),
                                 "load_shift_changed_transfers_at_one_incident_word": dict(shifted_same),
                                 "archive_producer_sha256": digest((LAW / "coupled/electric_run.cpp").read_bytes()),
                                 "registered_electric_source_sha256": digest((LAW / "electric.py").read_bytes())},
            "circuit": {"closed_words_rejoined": len(echoes), "sharp_round_trip_amplitudes": sorted({r["round_trip_amplitude"] for r in echoes}),
                        "commissioned_sharp_round_trip_bright_probability": str(round_trip_bright.pop()),
                        "commissioned_bright_probability": {str(s): {"flat_probe": str(kickback(s, 1)),
                                                                      "alternating_probe": str(kickback(s, -1))} for s in (-1, 0, 3)},
                        "commissioned_path_phase_positive_control_bright_probability": str(planted_bright.pop()),
                        "probe_words": 8},
            "closed_cut_countermodels": {"native_declared_calibration": native,
                                         "pure_Y_true_half_split_comparison": half,
                                         "per_load_offset_comparison": offset}}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path, required=True)
    cli.add_argument("--archive", type=Path, help="Optional mounted release observations folder, read-only")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    got = evaluate(args.collider, args.archive)
    if args.verify:
        require(matches(OUT, got), "Saved exact receipt differs")
        print("Verified OW-01: 459 exact comparisons, 15 circuit returns, two exact alternative charge assignments.")
    else:
        print(json.dumps(got, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
