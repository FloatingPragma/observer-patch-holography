"""Test whether any primitive booked port pulse acts uniformly on colour.

Run with --output FILE. By default the replay downloads six small archive files
and rebuilds the response table with the registered candidate. For an offline
mirror, use --archive DIRECTORY (containing level13/ and level202/) and
--table BINARY. The estimates use the chart-corrected held-code outcome.
"""

import argparse
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np


COUPLED = Path(__file__).resolve().parents[3] / "reciprocal_seam/coupled"
RER = COUPLED.parents[3]
RELEASE = "20261201-coupled-v2"
BASE = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}"
MANIFESTS = {
    "level13": "bf4b660be12f455ac1774f7a977636dbcfdab7c16791db9be11e1398a2606ec0",
    "level202": "90b5418f0ba3b1da046d8363733dd4ebf91371cbf9040b54a0f233976bcd60e4",
}
COLOUR = ("00-11", "11-22", "01_re", "01_im", "02_re", "02_im", "12_re", "12_im")
WEAK = ("33-44", "34_re", "34_im")
MEAN_ANALYZERS = (*COLOUR, *WEAK, "22-33")
FAMILY_SIZE = len(MANIFESTS) * (12 + len(MEAN_ANALYZERS))


def read_member(archive, run, name, expected):
    if archive is None:
        with urlopen(f"{BASE}/{run}/{name}", timeout=40) as response:
            data = response.read()
    else:
        data = (archive / run / name).read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"Checksum mismatch for {run}/{name}")
    return data


def estimate(totals, positive, calibration):
    """Equal-weight signed frequency contrast. Each row represents one port."""
    if np.any(totals <= 0) or np.any(positive > totals):
        raise ValueError("Missing or inconsistent detector records")
    rates = positive / totals
    difference = float(np.mean(rates[:, 0] - rates[:, 1]))
    # Conditional weighted Hoeffding for independent simulation draws at fixed
    # assignments. The sum of squared weights is sum(1/n) / number_of_ports².
    squared_weights = float(np.sum(1 / totals)) / len(totals) ** 2
    def interval(comparisons):
        radius = math.sqrt(math.log(2 * comparisons / 0.05) * squared_weights / 2)
        return [difference - radius, difference + radius]
    counts = [
        {"trials": int(totals[:, i].sum()), "positive": int(positive[:, i].sum())}
        for i in range(2)
    ]
    return {
        "plus_pulse": counts[0], "minus_pulse": counts[1],
        "registered_contrast": float(calibration), "measured_contrast": difference,
        "conditional_95_interval": interval(1),
        "simultaneous_95_interval": interval(FAMILY_SIZE),
    }


def source_table(temporary):
    subprocess.run([sys.executable, "-B", COUPLED / "make_tables.py", "--rer", RER,
                    "--repair", COUPLED, "--out", temporary], check=True)
    return Path(temporary) / "tables.bin"


def held_records(archive, run, table):
    manifest = json.loads(read_member(archive, run, "manifest.json", MANIFESTS[run]))
    if manifest["release"] != RELEASE or manifest["run"] != run:
        raise ValueError("Unexpected run identity")
    hashes = manifest["provenance"]["metadata_sha256"]
    contract = json.loads(read_member(archive, run, "tables.json", hashes["tables.json"]))
    if sha256(table.read_bytes()).hexdigest() != contract["tables_sha256"]:
        raise ValueError("Response table differs from the production table")
    # RSCPv2 header, frame, product, inverse, word lengths and port permutations.
    offset = 8 + 12**4 + 60**2 + 60 + 120 + 120 * 12
    probabilities = np.memmap(table, dtype="<f8", mode="r", offset=offset, shape=(120, 157, 24, 2))
    port_maps = np.asarray(contract["chart_action_order"])
    trial_ids = {
        tuple(tuple(pulse) for pulse in trial): i for i, trial in enumerate(contract["trials"])
    }
    trials = np.array([[trial_ids[tuple((int(port_map[port]), sign) for port, sign in word)]
                        for word in contract["trials"]] for port_map in port_maps])
    records = np.arange(len(port_maps))[:, None]
    returned = probabilities[records, trials, :, 1]
    if not np.allclose(returned, returned[0], rtol=0, atol=1e-12):
        raise ValueError("The corrected-held calibration changed with the chart")
    calibration = returned[0]
    # Select strongest pure-colour analyzer from calibration alone per trial and
    # per sign-reversed port. These are retrospective, calibration-only choices.
    colour_indices = np.array([contract["analyzers"].index(label) for label in COLOUR])
    best_word = colour_indices[np.argmax(np.abs(calibration[:, colour_indices] - 0.5), axis=1)]
    signed_trials = np.array([[trial_ids[((port, sign),)] for sign in (1, -1)] for port in range(12)])
    signed = calibration[signed_trials[:, 0]] - calibration[signed_trials[:, 1]]
    best_port = colour_indices[np.argmax(np.abs(signed[:, colour_indices]), axis=1)]
    raw = read_member(archive, run, "detector-counts.npz", hashes["detector-counts.npz"])
    with np.load(io.BytesIO(raw), allow_pickle=False) as counts:
        totals = counts["unformed_n"][records, trials, :].sum(axis=0)
        positive = counts["unformed_return_plus"][records, trials, :].sum(axis=0)
    return manifest, contract, calibration, best_word, best_port, signed_trials, totals, positive


def all_words(contract, calibration, totals, positive, analyzers):
    """A colour-uniform pulse gives probability 1/2 on a pure colour blade."""
    from collections import Counter

    words = contract["trials"]
    signs = Counter(tuple(sign for _, sign in word) for word in words)
    if signs != {(): 1, (1,): 12, (-1,): 12, (1, 1): 132}:
        raise ValueError("Unexpected registered pulse grammar")
    tested = []
    for index, word in enumerate(words):
        if not word:
            continue
        j = analyzers[index]
        n, k = int(totals[index, j]), int(positive[index, j])
        delta = k / n - 0.5
        radius = math.sqrt(math.log(2 * 156 * len(MANIFESTS) / 0.05) / (2 * n))
        tested.append({
            "trial": index, "pulses": word, "analyzer": contract["analyzers"][j],
            "trials": n, "positive": k, "signed_difference_from_half": delta,
            "calibrated_difference_from_half": float(calibration[index, j] - 0.5),
            "simultaneous_95_interval": [delta - radius, delta + radius],
        })
    rejected = [x["trial"] for x in tested if not x["simultaneous_95_interval"][0]
                <= 0 <= x["simultaneous_95_interval"][1]]
    return {"colour_uniform_null_probability": 0.5, "comparisons": 156 * len(MANIFESTS),
            "resolved_nonuniform_word_count": len(rejected),
            "total_tested_colour_readings": sum(x["trials"] for x in tested), "tests": tested}


def test_board(archive, run, table):
    manifest, contract, calibration, best_word, chosen, signed_trials, n, k = held_records(archive, run, table)
    labels = contract["analyzers"]
    totals, positive = n[signed_trials], k[signed_trials]
    contrasts = calibration[signed_trials[:, 0]] - calibration[signed_trials[:, 1]]
    ports = []
    for port, analyzer in enumerate(chosen):
        result = estimate(totals[port:port+1, :, analyzer], positive[port:port+1, :, analyzer],
                          contrasts[port, analyzer])
        ports.append({"port": port, "analyzer": labels[analyzer], **result})
    means = {}
    for label in MEAN_ANALYZERS:
        analyzer = labels.index(label)
        means[label] = estimate(totals[:, :, analyzer], positive[:, :, analyzer],
                                contrasts[:, analyzer].mean())
    resolved = [entry["port"] for entry in ports
                if not entry["simultaneous_95_interval"][0] <= 0 <= entry["simultaneous_95_interval"][1]]
    return {
        "reporting_observers": manifest["owners"], "manifest_sha256": MANIFESTS[run],
        "table_sha256": contract["tables_sha256"],
        "counts_sha256": manifest["provenance"]["metadata_sha256"]["detector-counts.npz"],
        "ports_resolving_nonuniform_colour": resolved, "individual_ports": ports,
        "equal_weight_mean_of_twelve_separate_port_exposures": means,
        "finite_word_colour_control": all_words(contract, calibration, n, k, best_word),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="oph-colour-control-") as temporary:
        table = args.table
        if table is None:
            table = source_table(temporary)
        boards = {run: test_board(args.archive, run, table) for run in MANIFESTS}
    report = {
        "release": RELEASE, "source": BASE,
        "instrument": "Reversing the booked finite pulse at one native port and comparing the chart-corrected held-reference detector. Full finite-angle probabilities are used.",
        "colour_test": "A colour-uniform action gives zero on every traceless within-colour analyzer. For each port the eight colour analyzers are ranked by absolute calibrated signed contrast. The first maximum in the documented order is tested.",
        "weak_only_ambiguity": "Each H_p = P_p minus Q_p gives weak eigencharges 0 and -1 on its own fixed eigendirections. The weak determinant has generator -1. Yet its colour generator P_p is rank one rather than I_3/3. A singlet and a doublet alone cannot reject this colour admixture unless restriction to the neutral electroweak plane is already established.",
        "finite_word_implication": "Each registered non-idle word touches at most two rank-one rays of a three-dimensional colour block. A common orthogonal spectator has eigenvalue one. The colour determinant is exp(+i pi/6), exp(-i pi/6), or exp(i pi/3), so the colour block cannot equal a scalar. Returned charts conjugate these words and preserve the result. The identity leaves all weak directions unchanged. The 312-word observational family compares to a calibrated half probability and has its own joint 95 percent coverage.",
        "colour_order": list(COLOUR), "simultaneous_tests": FAMILY_SIZE,
        "uncertainty": "Conditional Hoeffding, with a union bound on 12 individual colour contrasts and 12 separately prepared port-average contrasts per board. This covers simulator draws at fixed assignments and calibrated settings.",
        "mean_scope": "The equally weighted mean is computed from twelve separate signed experiments. On its internal colour and weak analyzers the calibrated mean contrast vanishes. The between-block detector remains sensitive to the central response. This statistical mean supplies no separate emitted field.",
        "physical_scope": "These tests classify booked current pulses on held five-level stocks. The measurements do not supply the emission, free flight, independent transverse read, or charge coupling of a travelling mode.",
        "boards": boards,
    }
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for run, result in boards.items():
        print(f"{run}: {len(result['ports_resolving_nonuniform_colour'])}/12 ports reject uniform colour")


if __name__ == "__main__":
    main()
