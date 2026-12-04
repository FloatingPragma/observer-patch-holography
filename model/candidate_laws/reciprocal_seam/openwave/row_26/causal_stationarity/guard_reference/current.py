"""Predict and compare both signed flux changes of a native two-birth preparation."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import struct
from urllib.request import Request, urlopen

from model.candidate_laws.reciprocal_seam import electric
from model.experiments.joined_seam import replay
from .camera import CAMERA_SHA, MANIFEST_SHA, PUBLIC, RELEASE, RUN


HERE = Path(__file__).resolve().parent
WORDS = tuple(product(range(2), repeat=2))
READINGS = (-1, 0, 1)  # signed change in units of e
ELECTRIC_SHA = "af917ddc91d711831a19580d36d60439f8537f5575e9040bd96ee431cfb8e557"


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def branches(bit, reference):
    initial = (electric.DOUBLE, electric.VACANT) if bit else (electric.VACANT, electric.DOUBLE)
    answers = []
    for term in electric.repair_terms(*initial, flux=reference):
        meters = electric.ElectricField([(0, 1)], {(0, 1): reference})
        meters.apply_term(0, 1, term)
        delta = (meters.read(0, 1) - reference) / 3
        charge = Fraction(electric.CHARGE_THIRDS[term.left], 3)
        check(meters.read(1, 0) + reference == -3 * delta, "Reverse current differs")
        check(delta - charge == bit, "Charge and transfer do not recover the input")
        check(term.collar[1] == (2 if bit else -2), "Wrong oriented collar")
        answers.append((delta, charge, term.collar[0], Fraction(term.amplitude ** 2)))
    check(len(answers) == 4 and sum(x[3] for x in answers) == 1, "Incomplete native write")
    return answers


def detector(weights):
    """Native branch law given a two-birth herald, in the chosen reading directions."""
    check(len(weights) == 4 and all(w >= 0 for w in weights) and sum(weights) > 0,
          "Invalid sign reference")
    check(weights[0] == weights[3] and weights[1] == weights[2], "Expected two fair signs")
    priors = [Fraction(w, sum(weights)) for w in weights]
    current, weak, coins = Counter(), Counter(), Counter()
    joint = Counter()
    for (x, y), prior in zip(WORDS, priors, strict=True):
        # Distinct known opening readings check that only changes enter the prediction.
        for a, b in product(branches(x, Fraction(2, 5)), branches(y, Fraction(-7, 4))):
            ja, qa, ca, pa = a
            jb, qb, cb, pb = b
            weight = prior * pa * pb
            current[ja, jb] += weight
            weak[qa, qb] += weight
            coins[ca, cb] += weight
            joint[ca, cb, ja, jb] += weight
    check(weak == dict.fromkeys(product((-1, 0), repeat=2), Fraction(1, 4)), "Charged stock bias")
    check(coins == dict.fromkeys(WORDS, Fraction(1, 4)), "Coin bias")
    # Conditional on every fixed pair of recorded native coins, currents have the same law.
    for ca, cb in WORDS:
        for ja, jb in product(READINGS, repeat=2):
            check(4 * joint[ca, cb, ja, jb] == current[ja, jb], "Coin controls current")
    # Independent charge-change calculation: a sign survives with probability 1/2.
    for ja, jb in product(READINGS, repeat=2):
        expected = sum(p / 4 for (x, y), p in zip(WORDS, priors, strict=True)
                       if ja in (0, 2*x-1) and jb in (0, 2*y-1))
        check(expected == current[ja, jb], "Complete two-link detector differs")
    rows = [[current[a, b] for b in READINGS] for a in READINGS]
    margins = [Fraction(1, 4), Fraction(1, 2), Fraction(1, 4)]
    check([sum(r) for r in rows] == [sum(c) for c in zip(*rows)] == margins, "Changed one-link law")
    q = priors[0] + priors[3]
    covariance = sum(a * b * current[a, b] for a, b in product(READINGS, repeat=2))
    check(covariance == (2*q-1)/4, "Covariance differs from the sign projection")
    unsigned = Counter()
    for (ja, jb), p in current.items():
        unsigned[abs(ja), abs(jb)] += p
    check(unsigned == dict.fromkeys(WORDS, Fraction(1, 4)), "Unsigned heads depend on sign bias")
    return {
        "sign_agreement": str(q), "sign_word_probabilities": list(map(str, priors)),
        "joint_current_e": [[str(v) for v in row] for row in rows],
        "covariance_e_squared": str(covariance),
        "second_current_given_first_minus_zero_plus": [
            [str(v / sum(row)) for v in row] for row in rows],
        "released_left_charge_probabilities_mm_m0_0m_00": [str(weak[p]) for p in product((-1, 0), repeat=2)],
        "magnitudes_00_01_10_11": [str(unsigned[p]) for p in WORDS],
    }


def archive_readings(camera_path, manifest_path, public=False):
    raw, manifest = camera_path.read_bytes(), manifest_path.read_bytes()
    check(sha256(raw).hexdigest() == CAMERA_SHA and sha256(manifest).hexdigest() == MANIFEST_SHA,
          "Wrong electric archive")
    manifest = json.loads(manifest)
    packet = json.loads(raw)
    check((packet["run"], packet["release"]) == (RUN, RELEASE), "Wrong camera release")
    electric_file = manifest["files"][RUN + "/material/electric.i8"]
    check(electric_file["sha256"] == ELECTRIC_SHA, "Wrong electric records")
    rows = {r[0]: r for r in packet["nodes"]}
    if public:
        first = min(r[2] for r in rows.values())
        last = max(r[2] for r in rows.values())
        lo, hi = 8*first, 8*(last+1)-1
        check(hi-lo < 7_000_000, "Electric range exceeds camera")
        request = Request(PUBLIC + "material/electric.i8", headers={"Range": f"bytes={lo}-{hi}"})
        with urlopen(request, timeout=30) as reply:
            check(reply.status == 206 and reply.headers["Content-Range"] ==
                  f"bytes {lo}-{hi}/{electric_file['bytes']}", "Unexpected electric extent")
            data = reply.read(hi-lo+2)
        check(len(data) == hi-lo+1, "Incomplete public range")
        for r in rows.values():
            check(list(struct.unpack_from("8b", data, 8*r[2]-lo)) == r[8], "Different public electric row")
    actual = {}
    counts = Counter()
    canonical = []
    for a, row in sorted(rows.items()):
        for s, (b, word) in enumerate(zip(row[4], row[6], strict=True)):
            if b not in rows or b < a or word >> 4 != 1:
                continue
            peer = rows[b]
            t = row[5][s]
            reverse_word = peer[6][t]
            check(peer[4][t] == a and peer[5][t] == s and peer[7][t] == row[7][s] > 0
                  and reverse_word == (16 | (word & 3) << 2 | (word >> 2 & 3)), "Unpaired birth")
            current = row[8][s]
            check(current in (-3, 0, 3) and peer[8][t] == -current, "Unpaired electric transfer")
            for u, v, r, w, j in [(a, b, row, word, current), (b, a, peer, reverse_word, -current)]:
                q0, q1 = r[8][5:7]
                check(q0 in (0, -3) and q1 in (0, -3) and q1-j == q0, "Inconsistent local charge")
                bit = int(q1-j == -3)
                check(w & 3 == 2*bit, "Independent birth orientation disagrees")
                actual[u, v] = [j, q1, bit]
            check(row[8][6]+peer[8][6] == -3, "Incorrect closing weak pair")
            counts[actual[a, b][2], current//3] += 1
            canonical.append([a, b, row[2], peer[2], current, row[8][6], peer[8][6]])
    return actual, {
        "camera_owners": len(rows), "two_ended_births": len(canonical),
        "sorted_birth_and_electric_readings_sha256":
            sha256(json.dumps(canonical, separators=(",", ":")).encode()).hexdigest(),
        "counts_by_left_double_bit_and_current_minus_zero_plus":
            [[counts[k, j] for j in READINGS] for k in range(2)],
    }


def oriented(weights, sides):
    return [weights[2*(x ^ sides[0]) + (y ^ sides[1])] for x, y in WORDS]


def compare(name, pairs, weights, actual, *, sides=(0, 0)):
    endpoints = [p[::-1] if side else p for p, side in zip(pairs, sides, strict=True)]
    current = detector(oriented(weights, sides))
    raw = [actual[tuple(p)] for p in endpoints]
    (ja, qa, x), (jb, qb, y) = raw
    check(current["joint_current_e"][1+ja//3][1+jb//3] != "0"
          and oriented(weights, sides)[2*x+y], "Archive outside predicted support")
    return {"selection": name, "oriented_births": endpoints,
            "archived_signed_increment_thirds": [ja, jb],
            "archived_released_left_charge_thirds": [qa, qb],
            "archived_recovered_double_bits": [x, y], **current}


def acquire(camera_path, manifest_path, public):
    actual, census = archive_readings(camera_path, manifest_path, public)
    evidence = json.loads((HERE / "camera.json").read_bytes())
    masks = json.loads((HERE / "mask.json").read_bytes())
    check(evidence["camera_sha256"] == masks["level202"]["camera_sha256"] == CAMERA_SHA,
          "Different source selections")
    result = []
    for i, aperture in enumerate(evidence["apertures"]):
        name = ["original", "cofacial", "bridge_A", "bridge_B", "bridge_C"][i]
        pairs = aperture["births"]
        weights = aperture["unreported_guards_summed"]["weights"]
        result.append(compare(name + "_lexical", pairs, weights, actual))
        check(result[-1]["archived_recovered_double_bits"] == aperture["archived_left_double_bits"],
              "Electrical reconstruction disagrees with the material record")
        if "shared_owner" in aperture:
            sides = aperture["shared_owner"]["endpoint_sides"]
            result.append(compare(name + "_shared_owner_facing", pairs, weights, actual, sides=sides))
        if name == "cofacial":
            result.append(compare("cofacial_registered_electrical_orientation", pairs, weights, actual,
                                  sides=(0, 1)))
    for name in ("forced_equal", "forced_opposite"):
        arm = masks["level202"]["arms"][name]
        result.append(compare(name + "_mask_visible", arm["oriented_births"],
                              arm["conditional_relative_weights_00_01_10_11"], actual))
    # Independently park both writes on the same pair of seams. The flux detector
    # compares its two owner readings before and after the booked identity interval.
    links = [tuple(p) for p in evidence["apertures"][2]["births"]]
    reference = dict(zip(links, (Fraction(3, 5), Fraction(-5, 6)), strict=True))
    parked = electric.ElectricField(links, reference)
    parked_changes = [parked.read(a, b) - reference[a, b] for a, b in links]
    check(parked_changes == [0, 0], "Parked detector changed")
    return {"release": RELEASE, "run": RUN, "manifest_sha256": MANIFEST_SHA,
            "camera_sha256": CAMERA_SHA, "electric_i8_sha256": ELECTRIC_SHA,
            "operator_sources": {p.name: sha256(p.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
                                 for p in (Path(electric.__file__), Path(replay.__file__))},
            "current_bins_in_e": list(READINGS), "archive_checks": census, "apertures": result,
            "parked_two_link_instrument": {"active_births": 0,
                                          "signed_increment_thirds": [int(q) for q in parked_changes],
                                          "probability_zero_on_both": "1"}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--camera", type=Path, required=True)
    cli.add_argument("--manifest", type=Path, required=True)
    cli.add_argument("--public-electric", action="store_true", help="compare all camera electric bytes to public range")
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(acquire(args.camera, args.manifest, args.public_electric), indent=2) + "\n"
    if args.verify:
        check(output == (HERE / "current.json").read_text(), "Different two-link electric response")
        print("Verified both electric heads, all sharp branches and the archived two-ended births.")
    else:
        print(output, end="")
