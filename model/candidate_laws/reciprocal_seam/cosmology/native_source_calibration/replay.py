"""Replay two distinguishable sharp outputs of one latest-law repair and audit work rank."""

import argparse
from fractions import Fraction
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from struct import iter_unpack, pack
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

from ...electric import ElectricField
from ...electric_archive import compile_reader
from ...thermal_probes.work.work_probe import instrument, observed, trial


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"
FRONT, PEER = 17, 28
WORK_PAIRS = ((17, 28), (10, 11), (122, 125))  # donor, vacancy, in the order k = 1, 2, 3
SHOTS = range(6)


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def digest(data):
    return sha256(data).hexdigest()


def det2(a, b):
    return a[0] * b[1] - a[1] * b[0]


def circulation_control(peers, back, rows, electric, donor_slot):
    start = FRONT, donor_slot
    dart, face = start, []
    while dart[0] not in face:
        owner, slot = dart
        face.append(owner)
        dart = peers[owner][slot], (back[owner][slot] + 1) % 3
    require(dart == start and face == [17, 28, 22, 9, 14, 2], "Named native face differs")
    rim = list(zip(face, face[1:] + face[:1], strict=True))
    initial = {}
    for i, j in rim:
        p = peers[i].index(j)
        q = back[i][p]
        require(peers[j][q] == i and rows[i][4 + p] >> 4 < 2 and rows[j][4 + q] >> 4 < 2,
                "The face wraps an unadmitted comparison")
        initial[i, j] = electric[i][p]
        require(electric[j][q] == -initial[i, j], "Face requires two reciprocal primary words")

    live = ElectricField(rim, initial, faces=[face])
    parked = ElectricField(rim, initial)
    d0 = live.divergence()
    live.step()
    parked.step()
    d1 = live.divergence()
    expected = {edge: q - Fraction(sum(initial.values()), 9) for edge, q in initial.items()}
    require(sum(initial.values()) == 3 and d1 == d0 and parked.divergence() == d0 and
            all(live.read(*edge) == q and parked.read(*edge) == initial[edge] for edge, q in expected.items()) and
            live.read(PEER, FRONT) == -live.read(FRONT, PEER) and live.read(FRONT, PEER) == Fraction(8, 3),
            "Source-free circulation failed the independent exact face recurrence")
    forward = [[i, j, str(initial[i, j]), str(live.read(i, j))] for i, j in rim]
    field_row = [-1, 3, live.read(FRONT, PEER)]
    rows_with_control = [[-1, 0, 0], [-1, 3, 3], field_row]
    det = -det2(rows_with_control[1][1:], rows_with_control[2][1:])
    require(det == 1, "Face control failed to make the individual seam column independent")
    live.step(inverse=True)
    require(all(live.read(*edge) == q for edge, q in initial.items()), "Face reversal lost its input")
    return {"scope": "one declared source-free native face step on fresh matched terminal primary records, not calorimetry",
            "oriented_enrolled_face_addresses": face, "step_size": "1/3", "initial_face_value": 0,
            "edge_start_and_after_in_charge_thirds": forward,
            "charge_divergence_by_owner_unchanged": {str(a): str(d) for a, d in sorted(d1.items())},
            "curl_off_selected_seam": str(parked.read(FRONT, PEER)),
            "rows_load_charge_birth_seam_flux": [[str(x) for x in row] for row in rows_with_control],
            "determinant": str(det), "inverse_recovers_preparation": True}


def study(archive):
    path = archive / "level2/manifest.json"
    raw_manifest = path.read_bytes()
    require(digest(raw_manifest) == MANIFEST, "Manifest mismatch")
    m = json.loads(raw_manifest)
    require(m["release"] == RELEASE and m["run"] == "level2" and m["closure_certified"] and
            m["reporting_owners"] == m["owners"] == 320, "Not the registered Level 2 sphere")
    for key, name in (("native_kernel_sha256", "coupled_run.cpp"), ("electric_kernel_sha256", "electric_run.cpp")):
        require(digest((LAW / "coupled" / name).read_bytes()) == m[key], f"Wrong producer {name}")
    hashes = {}

    def read(name):
        raw = (archive / name).read_bytes()
        pin = m["files"][name]
        require(digest(raw) == pin["sha256"] and len(raw) == pin["bytes"], f"Mismatch {name}")
        hashes[name] = pin["sha256"]
        return raw

    prefix = "level2/material/"
    files = {key: read(prefix + key) for key in ("rows.u8", "neighbors.u32", "reverse.u8")}
    receipt = json.loads(read(prefix + "electric-summary.json"))
    reference = read(prefix + "electric.i8")
    require(receipt["producer_sha256"] == m["electric_kernel_sha256"] and receipt["release"] == RELEASE and
            receipt["shot"] == 0 and receipt["seed"] == m["seed"] and receipt["unit"] == "e/3" and
            receipt["record_bytes"] == 8 and receipt["missing_i8"] == -128 and
            receipt["electric_sha256"] == digest(reference) and
            all(hashes[prefix + k] == h for k, h in receipt["input_sha256"].items()),
            "Electric cohort does not match the registered material preparation")
    charge = receipt["charge_thirds"]
    require(charge == [0, 1, 1, 1, 0, -3, -3], "Calibration changed")
    rows = [files["rows.u8"][i:i+48] for i in range(0, len(files["rows.u8"]), 48)]
    peers = tuple(list(x) for x in iter_unpack("<3I", files["neighbors.u32"]))
    back = tuple(iter_unpack("3B", files["reverse.u8"]))
    history = observed(lambda i: (peers[i], rows[i]))
    s = peers[FRONT].index(PEER)
    t = back[FRONT][s]
    require(peers[PEER][t] == FRONT and back[PEER][t] == s and
            [rows[a][j] for j in (0, 1) for a in (FRONT, PEER)] == [2, 0, 1, 1],
            "Wrong material comparison")
    collar = sorted(set(peers[FRONT] + peers[PEER]) - {FRONT, PEER})
    require(not any(e[-1] == 1 for a in collar for e in history(a)[2]),
            "One of the fixed neighbours has a changing primary charge")

    # It is the same pair that the cooled sphere's observer 0 can name. Both
    # origin labels in that journal carry their registered initial load only.
    with np.load(BytesIO(read(m["journal"])), allow_pickle=False) as z:
        require(z["primary_rows"].tobytes() == files["rows.u8"], "Journal preparations differ")
        words = z["first_receipts"][0]
    def first(owner):
        lab = int(words[owner])
        require(lab != 65535 and ((lab >> 2) & 3) == rows[owner][0], "Observer 0 cannot confirm this load")
        return {"native_address": owner, "first_load": (lab >> 2) & 3,
                "delivery_version": lab >> 4, "delivery_slot": lab & 3}

    new = {}
    with TemporaryDirectory(prefix="oph-source-calibration-") as tmp:
        tmp = Path(tmp)
        for file, contents in files.items():
            (tmp / file).write_bytes(contents)
        (tmp / "charges").write_bytes(bytes(q & 255 for q in charge))
        binary = tmp / "electric_run"
        compile_reader(binary)
        for shot in SHOTS:
            out = tmp / f"shot-{shot}.i8"
            run = subprocess.run([binary, tmp, str(m["owners"]), "implicit", str(m["seed"]),
                                  str(shot), tmp / "charges", out], check=True, capture_output=True)
            raw = out.read_bytes()
            if shot == 0:
                require(raw == reference and json.loads(run.stdout) == receipt["counts"],
                        "Latest electric production replay differs from deposited shot zero")
            new[shot] = (digest(raw), tuple(iter_unpack("8b", raw)))

    def primary_word(row):
        return (*row[:3], row[5], row[6])

    def acquire(shot):
        raw_hash, e = new[shot]
        seed = m["seed"]
        choice = sha256(b"reciprocal-seam-electric\0" + pack("<4Q", seed, shot, FRONT, PEER)).digest()[0] & 1
        base = ground, vacancy = -3, 0
        end = (0, -3) if choice else base
        require((e[FRONT][5], e[PEER][5]) == base and (e[FRONT][6], e[PEER][6]) == end,
                "Independent SHA-256 replay of the sharp channel disagrees")
        local_flux = (e[FRONT][s], e[PEER][t])
        require(local_flux == tuple(b - a for a, b in zip(base, end, strict=True)) and sum(local_flux) == 0,
                "Both calibrated stock readings do not reconstruct the signed seam report")
        for owner in collar:
            if owner == 19:
                meter = -3
            else:
                check = 255
                index = 0
                while check == 255:
                    check = sha256(b"reciprocal-seam-electric-stock\0" +
                                   pack("<4Q", seed, shot, owner, index)).digest()[0]
                    index += 1
                meter = charge[1 + check % 5]
            require(e[owner][5:7] == (meter, meter), "The independently read collar preparation differs")
        return {"shot": shot, "electric_output_sha256": raw_hash, "sharp_branch": "move" if choice else "stay",
                "donor_vacancy_initial_charge_thirds": [ground, vacancy],
                "donor_vacancy_settled_charge_thirds": list(end), "paired_flux_thirds": list(local_flux),
                "donor_and_vacancy_primary_words": [primary_word(e[a]) for a in (FRONT, PEER)],
                "unchanged_neighbour_primary_words": [primary_word(e[a]) for a in collar]}

    reports = {i: acquire(i) for i in SHOTS}
    # First pair in earliest completing shot order, conditioned only on a
    # different target branch and equality of the prescribed control words.
    i, j = next((i, j) for j in SHOTS for i in range(j) if reports[i]["sharp_branch"] != reports[j]["sharp_branch"] and
                reports[i]["unchanged_neighbour_primary_words"] == reports[j]["unchanged_neighbour_primary_words"])
    require((i, j) == (3, 5), "The registered matched pair changed")
    pair = {reports[v]["sharp_branch"]: reports[v] for v in (i, j)}
    design, closed = [], []
    for what in ("stay", "move"):
        use = pair[what]
        delta = use["paired_flux_thirds"]
        design.append([rows[FRONT][1] - rows[FRONT][0], delta[0]])
        closed.append([sum(rows[a][1] - rows[a][0] for a in (FRONT, PEER)), sum(delta)])
    require(design == [[-1, 0], [-1, 3]] and closed == [[0, 0], [0, 0]], "Expected observation ranks changed")
    face_control = circulation_control(peers, back, rows, new[pair["move"]["shot"]][1], s)

    def settled_before(owner, rank):
        # Independently decode initial and prior strict word from each row,
        # without consulting instrument()'s reconstructed history object.
        r = rows[owner]
        strict = [int.from_bytes(r[8 + 2 * k:10 + 2 * k], "little") for k in range(3) if r[4 + k] >> 4 == 1]
        return 1 if any(k < rank for k in strict) else r[0]

    closed_controls = []
    for k, (donor, vacuum) in enumerate(WORK_PAIRS, start=1):
        contact = next(e for e in history(donor)[2] if e[1] == vacuum)
        step = contact[0]
        require(contact[2:] == (2, 0, 1), "Work comparison must be a witnessed strict write")
        energy = instrument(history, [vacuum, donor], step)
        borders = {tuple(sorted((a, b))) for a in (donor, vacuum) for s, b in enumerate(peers[a])
                   if (rows[a][7] >> s) & 1 and (rows[b][7] >> back[a][s]) & 1}
        bonds = sum({settled_before(a, step), settled_before(b, step)} == {0, 2} for a, b in borders)
        require(bonds == k and energy((0, 2), "bond") == bonds and energy((1, 1), "bond") == 0,
                "Native complementary-bond invariant did not match the work instrument")
        probes = {style: trial((0, 2), ["repair"], energy, style) for style in ("site", "bond")}
        pointer = {style: p["weight_half_units"] for style, p in probes.items()}
        require(pointer == {"site": [2, 4], "bond": [2, k + 2]}, "Reversible pointer no longer distinguishes controls")
        closed_controls.append({"donor": donor, "vacancy": vacuum, "contact_order": step,
                                "removed_nonunit_loads_and_complementary_enrolled_bonds": [2, bonds],
                                "closed_weight_half_unit_trajectory_under_supplied_ledger": pointer,
                                "native_calorimeter_record_present": False})

    return {
        "release": RELEASE, "run": "level2", "manifest_sha256": MANIFEST, "seed": m["seed"],
        "native_kernel_sha256": m["native_kernel_sha256"], "electric_kernel_sha256": m["electric_kernel_sha256"],
        "verified_input_sha256": hashes, "registered_shot_0_reproduced_byte_for_byte": True,
        "nominated_strict_seam_donor_vacancy_and_reverse_slots": [[FRONT, s], [PEER, t]],
        "local_material_before_and_after": [[2, 0], [1, 1]], "named_receiver_0_origin_records": [first(a) for a in (FRONT, PEER)],
        "fixed_neighbour_addresses": collar, "sharp_draws_tested": list(SHOTS), "matched_pair": pair,
        "donor_design_columns_load_change_then_charge_change_thirds": design, "donor_design_determinant": det2(*design),
        "whole_pair_design_same_columns": closed, "whole_pair_rank": 0,
        "donor_common_collar_cost_column": [1, 1], "donor_signed_flux_column": [0, 3],
        "declared_face_circulation_control": face_control,
        "closure_controls": closed_controls,
        "site_bond_probe_scope": "conditional reversible weight with a supplied load ledger, not a native work or stress observation",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    rendered = json.dumps(study(args.archive), indent=2, allow_nan=False) + "\n"
    if args.verify:
        require(rendered == (HERE / "receipt.json").read_text(), "Replayed source-calibration receipt differs")
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
