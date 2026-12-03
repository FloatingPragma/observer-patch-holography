"""Test an effective singlet–triplet thermometer against original booked receiver readings."""

import argparse
from hashlib import file_digest
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta as beta_distribution


HERE = Path(__file__).resolve().parent
RUNS = HERE.parent / "runs"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def verify_file(path, expected):
    with path.open("rb") as source:
        require(file_digest(source, "sha256").hexdigest() == expected, f"Unexpected data: {path.name}")


def full_sphere(folder):
    identity = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    require(identity["passed"] and identity["owners_compared_exhaustively"] == 20*4**13,
            "Unverified v3 material identity")
    verify_file(folder/"manifest.json", identity["archived_manifest_sha256"])
    manifest = json.loads((folder/"manifest.json").read_text())
    digest = manifest["provenance"]["metadata_sha256"]["detector-counts.npz"]
    verify_file(folder/"detector-counts.npz", digest)
    with np.load(folder/"detector-counts.npz", allow_pickle=False) as counts:
        measured = {}
        for name, trials in (("idle", slice(0,1)), ("single_port", slice(1,25))):
            measured[name] = {}
            for label, key in (("equal","formed_return_equal"), ("trials","formed_n")):
                matrix = counts[key][:,trials,:,:].sum(axis=(0,1), dtype=np.int64)
                measured[name][label] = matrix.tolist()
    return measured, {"detector-counts.npz":digest, "manifest.json":identity["archived_manifest_sha256"]}


def slice_records(folder):
    receipt = json.loads((RUNS/"level202-r3000/level202-central.json").read_text())
    n = receipt["buffered_owners"]
    specs = {"rows.u8": ("u1",(n,48)), "neighbors.u32": ("<u4",(n,3)),
             "reverse.u8": ("u1",(n,3)), "core-mask.u8": ("u1",(n,))}
    arrays, pins = {}, {}
    for name,(dtype, shape) in specs.items():
        pins[name] = receipt["inputs_sha256"][name]
        verify_file(folder/name, pins[name])
        arrays[name] = np.memmap(folder/name, mode="r", dtype=dtype, shape=shape)
    rows, graph, reverse, core = [arrays[name] for name in specs]
    measured = {name: {label: np.zeros((3,3), dtype=np.int64) for label in ("equal","trials")}
                for name in ("idle","single_port")}
    for start in range(0,n,1<<18):
        block = rows[start:start+(1<<18)]
        chosen = (core[start:start+len(block)] != 0) & (block[:,2] == 2) & (block[:,22] == 1) & (block[:,29] < 25)
        senders = start + np.flatnonzero(chosen)
        receivers, partners = graph[senders,rows[senders,23]], graph[senders,rows[senders,3]]
        require(np.all(receivers<n) and np.all(partners<n), "Unbuffered booking")
        inside = (core[receivers] != 0) & (core[partners] != 0)
        senders, receivers, partners = senders[inside], receivers[inside], partners[inside]
        r = rows[senders]
        back = reverse[senders,r[:,23]]
        require(np.all(graph[receivers,back] == senders), "Nonreciprocal receiver")
        incoming, held = rows[receivers,37+back], rows[partners,46]
        require(np.all(incoming == 16 + 2*(r[:,35]&1) + (r[:,36]&1)) and
                np.all(held == (r[:,35]>>1) + (r[:,36]&2)) and np.all(rows[partners,45] == r[:,34]>>2),
                "Original pair copies disagree")
        axis1, axis2 = r[:,34]&3, r[:,34]>>2
        equal = (incoming&1) == (held>>1)
        for name, select in (("idle", r[:,29] == 0), ("single_port", r[:,29] > 0)):
            np.add.at(measured[name]["equal"], (axis1[select],axis2[select]), equal[select])
            np.add.at(measured[name]["trials"], (axis1[select],axis2[select]), 1)
    return {k:{s:v.tolist() for s,v in panel.items()} for k,panel in measured.items()}, pins


def evaluate(measured):
    summary = {}
    for name, panel in measured.items():
        n = np.asarray(panel["trials"]).diagonal()
        k = np.asarray(panel["equal"]).diagonal()
        require(np.all(n>0) and np.all(n>=k), "Invalid diagonal counts")
        triplet = float(np.sum(k/n)/2)
        # Each matched stock has one trial on one of three registered weak axes.
        # Weighted Hoeffding interval for the triplet projector on the common preparation.
        width = math.sqrt(math.log(2*4/.01) * float(np.sum(1/n)) / 8)
        summary[name] = {"equal":int(k.sum()), "matched_trials":int(n.sum()),
                         "inferred_triplet_fraction":round(triplet,6),
                         "simultaneous_99_bounds":[round(max(0,triplet-width),6),round(min(1,triplet+width),6)]}
    # In an isotropic Gibbs pair at gap Delta, q = 2/(exp(beta Delta)+3)
    # on every parallel axis. The one-sided exact binomial limits have joint
    # coverage of at least 99% on both carriers under the independent-trial model.
    idle = summary["idle"]
    k, n = idle["equal"], idle["matched_trials"]
    q_max = 1.0 if k == n else float(beta_distribution.ppf(1-.01/2, k+1, n-k))
    idle["gibbs_pair_beta_times_positive_gap_lower_99"] = (
        round(math.log(2/q_max-3),6) if q_max < 2/3 else None)
    idle["gibbs_pair_triplet_fraction_upper_99"] = round(min(1,1.5*q_max),6)
    summary["native_single_port_triplet_prediction_on_exact_singlet"] = round(math.sin(math.pi/12)**2,6)
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level13", type=Path)
    cli.add_argument("level202", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = {}
    for name, (data, pins) in (("level13",full_sphere(args.level13)), ("level202",slice_records(args.level202))):
        result[name] = {"counts_by_receiver_partner_axis":data, "input_sha256":pins, "readout":evaluate(data)}
    serial = json.dumps(result,indent=2)+"\n"
    if args.verify:
        require(serial == (HERE/"pair-thermometry.json").read_text(), "Receipt differs")
    else:
        print(serial,end="")
