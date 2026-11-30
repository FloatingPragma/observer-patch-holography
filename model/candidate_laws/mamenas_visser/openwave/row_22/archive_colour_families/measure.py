"""Compare quark and hadron detector records on the level-202 Visser archive."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser_defect_catalogue.particle_search import colour_and_nucleons as colour
from model.experiments.mamenas_visser_family_measurements.nucleons import measure as nucleon
from model.experiments.mamenas_visser_formation import dynamic_slice as sim

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_11.large_slice.sector_scan.__main__ import read_inputs


HERE = Path(__file__).resolve().parent
RUN = HERE.parents[1] / "row_11/large_slice/aws_1000_sweep_run.json"
RECEIPT = HERE / "records.json.gz"
FACES = tuple(sorted(tuple(sorted(face)) for face in cell().faces()))
BITS = 1 << np.arange(12)
STOPS = (1, 48, 1000)
STATIONS = (388591, 388627)
SHOTS = nucleon.SHOTS
CUBE = np.exp(2j * np.pi / 3)


def word_at(word, ports):
    return "".join(str(word >> p & 1) for p in ports)


def census_and_select(topology_path, words_path, run):
    top, words, histogram = read_inputs(topology_path, words_path, run)
    panels = [word_at(word, face) for word in range(4096) for face in FACES]
    atlas = {key: 0 for key in map("".join, product("01", repeat=3))}
    by_owner = Counter()
    edge_counts = Counter()
    for word, weight in enumerate(histogram.tolist()):
        start = len(FACES) * word
        local = Counter(panels[start : start + len(FACES)])
        for key, occurrences in local.items():
            atlas[key] += weight * occurrences
        occupations = {key.count("1") for key in local}
        for n in range(4):
            if n in occupations:
                by_owner[str(n)] += weight
        if {1, 2} <= occupations:
            by_owner["both 1 and 2"] += weight
        pair_types = Counter(word_at(word, edge).count("1") for edge in law.LABELLING)
        for key, occurrences in pair_types.items():
            edge_counts[str(key)] += weight * occurrences
    if sum(atlas.values()) != len(FACES) * run["core_owners"]:
        raise ValueError("Incomplete registered face census")
    if sum(edge_counts.values()) != len(law.LABELLING) * run["core_owners"]:
        raise ValueError("Incomplete registered seam census")

    core = np.flatnonzero(top.distance <= run["radius"])
    nearest = sorted(np.flatnonzero(top.distance <= 1), key=lambda i: (top.distance[i], i))
    base = int(top.meta["address_base"])

    def address(i):
        return base + int.from_bytes(top.address_suffixes[i], "big")

    owners = []
    for i in nearest:
        owner = address(i)
        gateways = []
        for slot, left in enumerate(top.ports[i]):
            other = int(top.neighbors[i, slot])
            right = int(top.ports[other, top.reverse_slots[i, slot]])
            pair = [int(left), right]
            gateways.append([int(left), pair if i < other else pair[::-1]])
        owners.append({"owner": str(owner), "reported_row": int(np.searchsorted(core, i)),
                       "sphere_distance": int(top.distance[i]), "sector_word": int(words[i]),
                       "gateways": gateways})
    return {"owners": run["core_owners"], "triangular_faces": dict(atlas),
            "owners_with_faces_by_mark_count": dict(by_owner),
            "local_seams_by_mark_count": dict(edge_counts)}, owners


def replay_owner(owner_record):
    """Reconstruct local analyzer frames only from the archived word and sign banks."""
    owner = int(owner_record["owner"])
    word = int(owner_record["sector_word"])
    if sim.source_words(202, (owner,), "native")[0] != word:
        raise ValueError("Sector word differs from registered formation draw")
    banks = np.frombuffer(bytes.fromhex(owner_record["banks_hex"]), dtype="u1").reshape(1000, 33)
    clicks = np.frombuffer(bytes.fromhex(owner_record["clicks_hex"]), dtype="<u2").reshape(1000, 2)
    sectors = (word & BITS) != 0
    frames = np.repeat(np.eye(3)[None, :, :], 12, axis=0)
    orders = np.repeat(frames[None, :, :, :], 2, axis=0)
    posts = [(edge, edge) for edge in law.LABELLING]
    posts.extend((pair, (port,)) for port, pair in owner_record["gateways"])
    draw = sim.wide_draws(202)
    held = {}
    for sweep, masks in enumerate(banks):
        internal = range(30) if sweep % 2 == 0 else range(29, -1, -1)
        for seam in (*internal, 30, 31, 32):
            pair, ports = posts[seam]
            turn = sim.rotation(*pair, int(masks[seam]).bit_count())
            for port in ports:
                start = 3 * sectors[port]
                block = turn[start : start + 3, start : start + 3]
                if np.any(block.imag):
                    raise ValueError("Nonreal rotation on the registered source")
                frames[port] = block.real @ frames[port]
                parity = sweep % 2
                orders[parity, port] = block.real @ orders[parity, port]
        prob = np.clip(1 - frames[:, 0, 0] ** 2, 0, 1)
        uniforms = draw(sweep, sim.READER, 0, (owner,), 24).reshape(2, 12)
        np.testing.assert_array_equal((uniforms < prob) @ BITS, clicks[sweep])
        if sweep + 1 in STOPS:
            held[sweep + 1] = (frames.copy(), orders.copy())
    return held


def source_modes(kind):
    if kind == "face":
        template = colour.density(colour.determinant())
        return {"native": nucleon.initial("sphere product"), "supplied determinant": template,
                "permutation mixture": np.diag(template.diagonal())}
    template = colour.density((np.eye(3) / np.sqrt(3)).ravel())
    return {"native": colour.density(np.eye(9)[0]), "supplied trace pair": template,
            "dephased trace pair": np.diag(template.diagonal())}


def face_tags(rng, rho, frames, settings):
    joint = nucleon.tensor(frames)
    arrival = joint @ rho @ joint.T
    return [colour.measure_tags(arrival, [frames[p] @ nucleon.BASES[k] for p, k in enumerate(setting)], rng)
            for setting in settings]


def read_face(banks, all_settings):
    # The four-basis and full tomography identities are those of the sphere assay.
    x = np.asarray(banks)
    if (x.shape != ((64 if all_settings else 4), 27) or np.any(x < 0)
            or np.any(x.sum(axis=1) != colour.SHOTS)):
        raise ValueError("Incomplete face banks")
    n = colour.SHOTS
    if all_settings:
        weights = nucleon.tomography()
        estimate = float((x * weights).sum() / n)
        half = radius(n, width=float(np.linalg.norm(np.ptp(weights, axis=1))))
        return nucleon.outward(max(0, estimate - half), min(1, estimate + half))
    digits = nucleon.DIGITS
    equal = sum(x[:, digits[:, i] == digits[:, j]].sum() for i, j in colour.PAIRS)
    distinct_tags = np.all([digits[:, i] != digits[:, j] for i, j in colour.PAIRS], axis=0)
    distinct = x[:, distinct_tags].sum(axis=1)
    half = radius(n)
    return nucleon.outward(max(0, 1 - equal / (3 * n) - 4 * half), min(1, min(distinct) / n + half))


def pair_tags(rng, rho, frames):
    turn = np.kron(*frames)
    arrival = turn @ rho @ turn.T
    banks = []
    for basis in colour.AXES:
        analysis = np.kron(frames[0] @ basis, frames[1] @ basis.conj())
        probabilities = np.diag(analysis.conj().T @ arrival @ analysis).real
        banks.append(counts(rng, probabilities, SHOTS).reshape(3, 3).tolist())
    return banks


def read_pair(banks):
    x = np.asarray(banks)
    if x.shape != (4, 3, 3) or np.any(x < 0) or np.any(x.sum(axis=(1, 2)) != SHOTS):
        raise ValueError("Incomplete trace pair banks")
    estimate = (np.trace(x, axis1=1, axis2=2).sum() / SHOTS - 1) / 3
    half = radius(SHOTS, width=2 / 3)
    return nucleon.outward(max(0, estimate - half), min(1, estimate + half))


def centre_test(rng, turns):
    first, second = turns
    relative = (first @ second).T @ (second @ first)
    # A uniform triplet and a coherent order switch compare both nontrivial cubic phases.
    trace = np.trace(relative) / 3
    readings = {}
    for sign in (1, -1):
        dark = (1 - np.real(CUBE**(-sign) * trace)) / 2
        bins = counts(rng, [dark, 1 - dark], SHOTS).tolist()
        calibrated_dark = (1 - np.real(CUBE**(-sign) * CUBE**sign)) / 2
        calibration = counts(rng, [calibrated_dark, 1 - calibrated_dark], SHOTS).tolist()
        half = radius(SHOTS)
        estimate = bins[0] / SHOTS
        readings[str(sign)] = {"dark_bright": bins,
                               "dark_interval": nucleon.outward(max(0, estimate - half), min(1, estimate + half)),
                               "calibration_phase_dark_bright": calibration}
    return readings


def material_reference(rng, marks):
    words = ["".join(tags) for tags in product("01", repeat=3) if tags.count("1") == marks]
    return dict(zip(words, counts(rng, [1 / 3] * 3, colour.SHOTS).tolist(), strict=True))


def measure_campaign(owners):
    rngs = [np.random.default_rng(seed) for seed in STATIONS]
    result = []
    for owner in owners:
        word = owner["sector_word"]
        faces = {}
        for face in FACES:
            total = word_at(word, face).count("1")
            if total in (1, 2):
                faces.setdefault(total, face)
        assays = []
        for sweep, (frames, orders) in replay_owner(owner).items():
            for total, face in sorted(faces.items()):
                bits = word_at(word, face)
                edge = next((p, q) for p, q in law.LABELLING if p in face and q in face
                            and word_at(word, (p, q)).count("1") == 1)
                stations = []
                for station, rng in enumerate(rngs):
                    frame = frames[list(face)]
                    settings = [(i,) * 3 for i in range(4)] if station == 0 else nucleon.SETTINGS
                    face_reports, pair_reports = {}, {}
                    for name, rho in source_modes("face").items():
                        tags = face_tags(rng, rho, frame, settings)
                        face_reports[name] = {"tag_counts": tags, "determinant_interval": read_face(tags, station == 1)}
                    for name, rho in source_modes("pair").items():
                        tags = pair_tags(rng, rho, frames[list(edge)])
                        pair_reports[name] = {"tag_counts": tags, "trace_interval": read_pair(tags)}
                    refs = [material_reference(rng, k) for k in (1, 2)]
                    stations.append({"station": "AB"[station], "face_receipts": face_reports,
                                     "pair_receipts": pair_reports, "material_references": refs,
                                     "relative_material_readings": [colour.relative_sector_count(bits, ref)
                                                                    for ref in refs],
                                     "cubic_centre_order_comparisons": {str(p): centre_test(rng, orders[:, p]) for p in edge}})
                assays.append({"sweep": sweep, "face": face, "face_word": bits,
                               "opposite_sector_edge": edge, "stations": stations})
        result.append({"owner": owner["owner"], "triangle_assays": assays})
    return result


def summarize(assays):
    result = {"face_panels": 0, "simulated_station_panels": 0, "face_fidelity": {}, "pair_fidelity": {},
              "cubic_centre_dark_lower": 1.0}
    for entry in assays:
        for face in entry["triangle_assays"]:
            result["face_panels"] += 1
            for station in face["stations"]:
                result["simulated_station_panels"] += 1
                for kind, key in (("face", "determinant"), ("pair", "trace")):
                    for arm, panel in station[f"{kind}_receipts"].items():
                        lo, hi = panel[f"{key}_interval"]
                        old = result[f"{kind}_fidelity"].setdefault(arm, [1.0, 0.0])
                        old[:] = min(old[0], lo), max(old[1], hi)
                for read in station["cubic_centre_order_comparisons"].values():
                    if any(r["calibration_phase_dark_bright"] != [0, SHOTS] for r in read.values()):
                        raise ValueError("Nontrivial centre calibration differs")
                    result["cubic_centre_dark_lower"] = min(result["cubic_centre_dark_lower"],
                                                          *(r["dark_interval"][0] for r in read.values()))
    return result


def verify_excerpt(selected, archive, source):
    verification = archive["independent_client_verification"]
    if source["uri"] != archive["prefix"] + "/full.records.npz":
        raise ValueError("Archive excerpt names a different S3 object")
    centre, *peers = selected
    if centre["owner"] != verification["center"] or len(peers) != 3:
        raise ValueError("Excerpt must cover the centre and its three neighbours")
    for key, registered in (("banks_hex", "center_bank_sha256"), ("clicks_hex", "center_click_sha256")):
        if sha256(bytes.fromhex(centre[key])).hexdigest() != verification[registered]:
            raise ValueError("Archived centre differs from the independently verified reference")
    payload = b"".join(bytes.fromhex(r[k]) for r in selected for k in ("banks_hex", "clicks_hex"))
    if sha256(payload).hexdigest() != source["excerpt_payload_sha256"]:
        raise ValueError("Excerpt payload differs from the retained accession")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--topology", type=Path)
    parser.add_argument("--words", type=Path)
    parser.add_argument("--extraction", type=Path, help="ETag-pinned four-owner extraction")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    archive_run = json.loads(RUN.read_bytes())
    run = archive_run["summary"]
    if args.record:
        if not all((args.topology, args.words, args.extraction)) or RECEIPT.exists():
            parser.error("recording requires topology, words, extraction and an absent receipt")
        census, selected = census_and_select(args.topology, args.words, run)
        excerpt = json.loads(args.extraction.read_bytes())
        captures = {r["reported_row"]: r for r in excerpt.pop("owners")}
        for record in selected:
            capture = captures[record["reported_row"]]
            if any(capture[k] != record[k] for k in ("owner", "sector_word")):
                raise ValueError("Selected owner differs from its archived capture")
            record.update(banks_hex=capture["banks_hex"], clicks_hex=capture["clicks_hex"])
        source = {**excerpt, "run_sha256": digest(RUN), "word_sha256": run["records_sha256"]["words"],
                  "topology_digest": run["topology_digest"], "instrument_sha256": digest(Path(__file__)),
                  "excerpt_payload_sha256": sha256(b"".join(bytes.fromhex(r[k]) for r in selected
                                                           for k in ("banks_hex", "clicks_hex"))).hexdigest()}
    else:
        retained = json.loads(gzip.decompress(RECEIPT.read_bytes()))
        census, selected, source = (retained[k] for k in ("census", "excerpts", "source"))
        if (digest(RUN) != source["run_sha256"] or digest(Path(__file__)) != source["instrument_sha256"]
                or source["word_sha256"] != run["records_sha256"]["words"]
                or source["topology_digest"] != run["topology_digest"]):
            raise ValueError("The run, instrument or registered inputs differ from the receipt")
        if args.topology or args.words:
            if not all((args.topology, args.words)):
                parser.error("census verification needs topology and words")
            actual, chosen = census_and_select(args.topology, args.words, run)
            if actual != census or any({k: observed[k] for k in expected} != expected
                                       for expected, observed in zip(chosen, selected, strict=True)):
                raise ValueError("Full-cut record census or selected cohort differs")
    verify_excerpt(selected, archive_run["archive"], source)
    assays = measure_campaign(selected)
    summary = summarize(assays)
    result = {"schema": "oph.mamenas-visser.ow22.archive-colour-families.v1", "source": source,
              "census": census, "excerpts": selected, "station_seeds": STATIONS,
              "tag_trials": {"face": colour.SHOTS, "pair_and_centre": SHOTS},
              "confidence": .99, "summary": summary, "assays": assays}
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        with RECEIPT.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise ValueError("Held observer counts differ")
    print(json.dumps({"census": census, "summary": summary}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
