"""Join exact collision tags and test a blind optical inverse on finite detector controls."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from ..candidate_identifiability.audit import records
from ..catalogue import CATALOGUE_SHA, FAMILIES, fetch_checked
from ...herald import quiet_return

HERE = Path(__file__).resolve().parent
ENCOUNTERS = HERE.parent / "particle_catalogue" / "encounter-audit.json"
PHOTON = HERE.parent / "photon-recoil.json"
BETA = HERE.parents[2] / "row_25" / "entropy-control.json"
DEFAULT_COLLIDER = HERE.parents[7] / "large-defect-collider/docs/LSS/data"


def authenticated(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Release changed at {path}")
    return data


def native_access(cache, collider):
    audit = json.loads(authenticated(ENCOUNTERS, "9910e5122a1b9048d22e8197609d27becf87bacc67411df72163a45117496b33"))
    manifest = json.loads(fetch_checked(cache / "catalogue.json", FAMILIES + "catalogue.json", CATALOGUE_SHA).read_text())
    census = {}
    for board, packet in audit["boards"].items():
        name = board + "-receipts.csv.gz"
        ledger = manifest["files"][name]
        tags = defaultdict(set)
        for record in records(fetch_checked(cache / name, ledger["url"], ledger["sha256"])):
            if record["active_axis"] == "Z":
                key = tuple(int(record[k]) for k in ("source_offset", "partner_offset", "component_id"))
                tags[key].add((int(record["receiver_offset"]), int(record["corrected_active"])))
        data = json.loads(gzip.decompress(authenticated(collider / packet["file"], packet["sha256"])))
        hits, fully_tagged = Counter(), []
        for native in data["rows"]:
            row = dict(zip(data["columns"], native, strict=True))
            if max(row["rank_a"], row["rank_b"]) >= row["contact_rank"]:
                raise ValueError("Encounter does not follow both source formations")
            keys = [tuple(row[f"{k}_{side}"] for k in ("offset", "partner", "component")) for side in ("a", "b")]
            deliveries = [sorted(tags.get(key, ())) for key in keys]
            accepted = sum(bool(ds) for ds in deliveries)
            hits[accepted] += 1
            if accepted == 2:
                fully_tagged.append({"two_facing_source_partner_component_keys": keys,
                                     "third_receiver_and_corrected_Z_at_each_source": deliveries,
                                     "native_service_rank": row["contact_rank"], "footprint_relation": row["kind"]})
        if sum(hits.values()) != packet["mutual_services"]:
            raise ValueError("Incomplete encounter ledger")
        census[board] = {"meetings_by_number_of_facing_stocks_with_Z_receipt": {str(k): hits[k] for k in (0, 1, 2)},
                         "fully_tagged_services": fully_tagged, "encounter_digest": packet["sha256"],
                         "receiver_digest": ledger["sha256"]}
    optics = json.loads(authenticated(PHOTON, "c6b19896abb8d3f5baf7cb416663624adac82cb16b27931ddadb846ce57552dd"))
    decay = json.loads(authenticated(BETA, "c8f11024eed01ec91f9fd133acccc9f7f411b0acaa0b9a35a78694886ae7bab3"))
    return {"boards": census, "quiet_return_verified_columns": quiet_return(),
            "face_tag_selection": "Original third-station corrected Z for each exact facing address, forming partner and footprint, on the separately booked terminal channel.",
            "native_optical_observations": optics["named_station_observations"],
            "beta_control_pairs": [b["offsets_candidate_partner"] for b in decay["births"]],
            "beta_control_scope": decay["scope"],
            "native_event_four_momentum": None,
            "reason": "These meetings enact the quiet identity. Their ledgers record facing ports and dependency order. No coincident calibrated two-photon four-vector or independently ranged track velocities were measured on these meetings."}


def minkowski(a, b):
    return a[0]*b[0] - sum(x*y for x, y in zip(a[1:], b[1:], strict=True))


def optical_sum(photons):
    if len(photons) != 2 or any(q[0] <= 0 or minkowski(q, q) != 0 for q in photons):
        raise ValueError("Need two future-null optical records")
    return tuple(a+b for a, b in zip(*photons, strict=True))


def predicted_total(energies, velocities):
    return tuple(sum(r*coordinate for r, coordinate in zip(energies, v, strict=True))
                 for v in zip(*velocities, strict=True))


def infer(photons, velocities):
    q = optical_sum(photons)
    a, b = velocities
    if any(u[0] <= 0 or minkowski(u, u) != 1 for u in velocities):
        raise ValueError("Need future unit timelike track velocities")
    d = minkowski(a, b)
    if d == 1:
        return None  # Co-moving tracks can expose their sum only.
    h, k = minkowski(q, a), minkowski(q, b)
    r = ((d*k-h)/(d*d-1), (d*h-k)/(d*d-1))
    if min(r) <= 0 or predicted_total(r, velocities) != q:
        return None
    return r


def interval_products(x, y):
    terms = [i*j for i in x for j in y]
    return min(terms), max(terms)


def difference(x, y):
    return x[0]-y[1], x[1]-y[0]


def calibration_bands(q, velocities, delta):
    # This rectangular bound includes all correlations in the supplied error boxes.
    interval = lambda v: (v-delta, v+delta)
    e, px = map(interval, q[:2])
    a0, ax = map(interval, velocities[0][:2])
    b0, bx = map(interval, velocities[1][:2])
    determinant = difference(interval_products(a0, bx), interval_products(ax, b0))
    if determinant[0] <= 0 <= determinant[1]:
        raise ValueError("Track uncertainty admits co-motion")
    inv = (1/determinant[1], 1/determinant[0])
    return tuple(interval_products(n, inv) for n in (
        difference(interval_products(e, bx), interval_products(px, b0)),
        difference(interval_products(a0, px), interval_products(ax, e))))


def control():
    # Fixed illustrative readouts in one independent optical energy unit.
    # Each track record is (gamma, gamma*velocity/c); both photon momenta use pc.
    parse = lambda rows: [tuple(map(F, row.split())) for row in rows]
    training = parse(["5/4 3/4 0 0", "13/12 -5/12 0 0"])
    photons = parse(["14/3 14/3 0 0", "9/2 -9/2 0 0"])
    held = parse(["5/3 0 4/3 0", "17/15 0 -8/15 0"])
    held_photons = parse(["6 0 6 0", "14/3 0 -14/3 0"])
    est = infer(photons, training)
    predicted = predicted_total(est, held)
    if predicted != optical_sum(held_photons) or infer(held_photons, held) != est:
        raise ValueError("Held-out event failed")
    wrong_angle = parse(["6 0 18/5 24/5", "14/3 0 -14/3 0"])
    if infer(wrong_angle, held) is not None or infer(photons, [training[0]]*2) is not None:
        raise ValueError("Mutated direction or co-moving control misidentified")
    delta = F(1, 1000)
    bands = calibration_bands(optical_sum(photons), training, delta)
    if not all(lo <= r <= hi for (lo, hi), r in zip(bands, est)) or bands[0][1] >= bands[1][0]:
        raise ValueError("Control lacks two resolved rest energies")
    return {"protocol": "Select a closed exclusive two-massive-track to two-photon event or its inverse. Measure both free tag velocities in a common frame and both photon energies and directions. Rest energies are fit without optical mass reference labels.",
            "control_scope": "Exact rational, artificial detector records in optical energy units. No physical particle data entered the control.",
            "inputs_training_photons_E_pxc_pyc_pzc": photons, "inputs_training_track_four_velocities": training,
            "recovered_rest_energies": est, "assumed_training_error_each_Q_and_U_time_or_x_component": delta,
            "error_boxes_for_recovered_rest_energies": bands,
            "heldout_track_four_velocities": held, "predicted_heldout_total_E_pxc_pyc_pzc": predicted,
            "heldout_photon_records": held_photons, "heldout_closure": True,
            "heldout_out_of_plane_photon_mutation_rejected": True, "co_moving_tracks_are_degenerate": True,
            "scope_of_closure": "Bound photons outside the aperture, other daughters, recoil on supports and binding or excitation changes. An invisible contribution inside the two-velocity span can bias inferred energies even when vector closure holds. A second independent event tests these effects.",
            "identity": "Blind stable mass clusters need independent charge, spin/statistics and interaction signatures on the same tracked excitations. Invisible neutral emission requires separate, constrained event kinematics and independent weak-response evidence."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("/tmp/oph-candidate-audit"))
    parser.add_argument("--collider-data", type=Path, default=DEFAULT_COLLIDER)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = {"native": native_access(args.cache, args.collider_data), "optical_control": control()}
    raw = json.dumps(result, indent=2, default=str) + "\n"
    target = HERE / "decay-access.json"
    if args.verify:
        if target.read_text() != raw:
            raise ValueError("Optical inverse or native receipt join differs")
        print("Verified collision tags, quiet returns, blind optical inversion and independent event closure.")
    else:
        target.write_text(raw)
