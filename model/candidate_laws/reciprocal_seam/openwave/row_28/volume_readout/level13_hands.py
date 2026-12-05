"""Date matched Level 13 protocol records with separate commissioned hands."""

import argparse
import json
from hashlib import sha256
from math import asin, ceil, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...row_03.local_clock_fringe.attachments import GAIN, GAPS, hand_chip


HERE = Path(__file__).resolve().parent
ARCHIVE = "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45"
CENTRE, BEACON = 0, 67108864
CAP = 16
SHOTS = 2**21
SEED = 2026120528
BUDGET = .01


def require(ok, message):
    if not ok:
        raise ValueError(message)


def programs():
    # Both are *simulator installations*, not proper clocks supplied by the
    # archive. The reducer does not use these exposures. The second setting
    # changes the beacon hand alone, with the exact same routing/event IDs.
    # Distinct phases mean the hands do not share an artificial time origin.
    return {
        "ordinary": {CENTRE: .19 + .20*np.arange(CAP+1), BEACON: .37 + .20*np.arange(CAP+1)},
        "changed_beacon_duty": {
            CENTRE: .19 + .20*np.arange(CAP+1), BEACON: .37 + .40*np.arange(CAP+1)},
    }


def acquire():
    h, preps = hand_chip()
    rng = np.random.default_rng(SEED)
    bank = {}
    for arm, hands in programs().items():
        bank[arm] = {}
        for owner, exposures in hands.items():
            probabilities = []
            for e in exposures:
                u = expm(-1j * e * h)
                probabilities.append([np.abs((u@v)[0])**2 for v in preps])
            bank[arm][owner] = rng.binomial(SHOTS, probabilities)
    return bank


def calibrate(counts, eps):
    """Decode two lines against local standards without consulting scheduling."""
    require(counts.shape == (CAP+1, 2, 2) and np.all((0 <= counts) & (counts <= SHOTS)),
            "Invalid event-to-count panel")
    c = counts / SHOTS - 1/6
    z = c[:, :, 0] + 1j*c[:, :, 1]
    radius = sqrt(2) * eps
    require(np.all(abs(z) > radius), "No resolved phases")
    err = np.arcsin(radius / abs(z))
    phase = np.unwrap(np.angle(z), axis=0)
    allowance = err[:-1] + err[1:]
    steps = np.diff(phase, axis=0)
    # Independently declared prior: the installed hand advances by less
    # than half a turn in each adjacent captured record, in either mode.
    require(np.all(steps - allowance > 0) and np.all(steps + allowance < pi),
            "Ambiguous phase lift on installed clock branch")
    return phase, err


def interval(panel, start, end):
    """Common exposure interval using the two read-only mode estimates."""
    require(0 <= start <= end <= CAP, "Invalid named local event pair")
    if start == end:
        return (0., 0.)
    phase, err = panel
    mid = (phase[end] - phase[start]) / GAPS
    half = (err[end] + err[start]) / GAPS
    lo, hi = float(max(mid-half)), float(min(mid+half))
    require(0 < lo <= hi, "Independent clock lines disagree")
    return lo, hi


def ratio(a, b):
    require(0 < b[0] <= b[1], "Unresolved denominating time")
    return a[0]/b[1], a[1]/b[0]


def sub(a, b):
    return a[0]-b[1], a[1]-b[0]


def outward(pair):
    n = 10**6
    return [floor(n*pair[0])/n, ceil(n*pair[1])/n]


def verified_inputs():
    paths = [HERE/"level13_echo/native-echo.json", HERE/"level13_transverse/results.json"]
    raw = [p.read_bytes() for p in paths]
    echo, trans = [json.loads(d) for d in raw]
    require(echo["manifest_sha256"] == ARCHIVE and echo["center"] == CENTRE and
            echo["beacon"] == BEACON, "Unexpected archive or instrumented observers")
    require(trans["manifest_sha256"] == echo["manifest_sha256"] and
            trans["release"] == echo["release"] and trans["last_certified_center_version"] == CAP,
            "Held route comes from a different run or window")
    return echo, trans, {f"{p.parent.name}/{p.name}": sha256(d).hexdigest()
                         for p, d in zip(paths, raw)}


def read_marks(train, panels, source, receiver):
    require(len(train) == 2 and train[0]["tag"] != train[1]["tag"] and
            all(x["source"] == source and x["receiver"] == receiver for x in train),
            "Two distinct IDs must name the same sender and receiver")
    a, b = train
    s = interval(panels[source], a["emission_version"], b["emission_version"])
    r = interval(panels[receiver], a["reception_version"], b["reception_version"])
    return {"tag_ids": [a["tag"], b["tag"]],
            "source_events": [[source, x["emission_version"]] for x in train],
            "receiver_events": [[receiver, x["reception_version"]] for x in train],
            "source": outward(s), "receiver": outward(r), "source_over_receiver": outward(ratio(s, r))}


def read_echoes(rows, panel):
    result = {}
    for e in rows:
        central = interval(panel[CENTRE], e["center_emit_version"], e["center_reply_version"])
        beacon = interval(panel[BEACON], e["beacon_receipt_version"], e["beacon_release_version"])
        result[str(e["wait_beacon_versions"])] = {
            "challenge_id": e["challenge_tag"], "reply_id": e["echo_tag"],
            "center_elapsed": outward(central), "beacon_service": outward(beacon),
            "center_dates": [[CENTRE, e[k]] for k in ("center_emit_version", "center_reply_version")],
            "beacon_dates": [[BEACON, e[k]] for k in ("beacon_receipt_version", "beacon_release_version")],
        }
    return result


def read_transverse(rows, panel):
    out = {}
    for launch, groups in rows["launches"].items():
        out[launch] = {}
        for side in ("B", "C"):
            tests = groups[side]
            out[launch][side] = {}
            for gate in ("unrestricted", "transverse_avoids_home"):
                tours = tests[gate]
                records = {}
                for direction in ("forward", "reverse"):
                    arrival = tours[direction]["arrival"]
                    if arrival is None:
                        records[direction] = None
                        continue
                    require(arrival[0] == CENTRE, "Transverse tour did not report home")
                    records[direction] = {"return_event": arrival, "elapsed": outward(
                        interval(panel[CENTRE], int(launch), arrival[1]))}
                out[launch][side][gate] = records
    return out


def report():
    echo, trans, digests = verified_inputs()
    raw = acquire()
    n = sum(x.size for arm in raw.values() for x in arm.values())
    eps = sqrt(log(2*n/BUDGET)/(2*SHOTS))
    panels = {arm: {owner: calibrate(x, eps) for owner, x in hands.items()}
              for arm, hands in raw.items()}
    marks = {}
    echoes = {}
    for arm, hands in panels.items():
        marks[arm] = {"outward": read_marks(echo["forward_marks"], hands, CENTRE, BEACON),
                      "inward": read_marks(echo["reverse_marks"], hands, BEACON, CENTRE)}
        echoes[arm] = read_echoes(echo["echoes"], hands)
    t = read_transverse(trans, panels["ordinary"])

    for arm, arms in marks.items():
        for direction, result in arms.items():
            expected = 1. if arm == "ordinary" else (.5 if direction == "outward" else 2.)
            lo, hi = result["source_over_receiver"]
            require(lo <= expected <= hi, "Clock lost known change of local duty")
            if arm != "ordinary":
                require(not lo <= 1 <= hi, "Instrument cannot distinguish different duties")
    for arm, result in echoes.items():
        difference = sub(result["2"]["center_elapsed"], result["0"]["center_elapsed"])
        require(result["0"]["beacon_service"] == [0., 0.] and difference[0] > 0 and
                result["2"]["beacon_service"][0] > 0, "Known wait is not distinguished")
        result["added_center_elapsed"] = outward(difference)

    early = t["1"]["B"]["unrestricted"]
    late = t["5"]["B"]["unrestricted"]
    delta = sub(early["forward"]["elapsed"], early["reverse"]["elapsed"])
    require(delta[0] > 0 and late["forward"] == late["reverse"], "Unexpected held equality test")
    return {
        "scope": "Commissioned spectral-hand detector counts on bounded native snapshot protocol events.",
        "release": "20261203-electric-seams-v1", "manifest_sha256": ARCHIVE,
        "routing_inputs_sha256": digests,
        "acquisition": {"copies_per_quadrature": SHOTS, "seed": SEED, "family_tail": BUDGET,
                        "proportion_halfwidth": eps, "spectral_gaps": GAPS,
                        "ideal_contrast": GAIN, "local_versions": list(range(CAP+1)),
                        "count_axis_order": ["local event", "mode", "quadrature"],
                        "count_axes": {"mode": ["slow", "fast"], "quadrature": ["cos", "sin"]},
                        "detector_counts": {a: {str(k): v.tolist() for k, v in h.items()}
                                            for a, h in raw.items()}},
        "matched_mark_elapsed_exposures": marks,
        "same_challenge_route_echo_controls": echoes,
        "transverse_local_elapsed_exposures": t,
        "early_transverse_forward_minus_reverse_decoded": outward(delta),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    req = p.parse_args()
    actual = json.dumps(report(), indent=2) + "\n"
    if req.verify:
        require(actual == (HERE/"level13-hands.json").read_text(), "Clock receipt differs")
        print("Verified separate Level 13 hand counts, matched tags, and route controls")
    else:
        print(actual, end="")


if __name__ == "__main__":
    main()
