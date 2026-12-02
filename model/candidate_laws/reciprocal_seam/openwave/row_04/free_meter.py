"""Give every site the same local weak analyzer after its ordinary material release."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP, charged_write


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "v3/runs"
REPEATS = 128
SEED = 2026120204
SIZE = len(LOADS)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def channels():
    # W is the actual blank-seam write. Tracing its written collar on a strict
    # column gives the two outgoing stocks. A quiet service unstages by W* W.
    supports = [charged_write(i, j) for i in range(SIZE) for j in range(SIZE)]
    labels = sorted(set().union(*supports))
    operator = np.array([[float(column.get(label, 0)) for column in supports] for label in labels])
    check(np.allclose(operator.T @ operator, np.eye(SIZE**2)), "Quiet restoration fails")
    strict = {}
    for i, j in [(VACANT, DOUBLE), (DOUBLE, VACANT)]:
        collar = {}
        for (coin, contrast, left, right), amplitude in supports[i*SIZE+j].items():
            vec = collar.setdefault((coin, contrast), np.zeros(SIZE**2))
            vec[left*SIZE+right] = float(amplitude)
        strict[(LOADS[i], LOADS[j])] = sum(np.outer(v, v) for v in collar.values())
    check(np.allclose(strict[0, 2], strict[2, 0]), "Strict charge orientation changes the weak effect")
    return strict


def effects():
    weak = np.eye(SIZE)[:, [WEAK_UP, WEAK_DOWN]]
    project = weak @ weak.T
    pauli = [np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
    for sigma in pauli:
        hand = weak @ sigma @ weak.T
        yield [(project-hand)/2, np.eye(SIZE)-project, (project+hand)/2]


def dense_check(pair):
    # Four weak-stock ports, with two independent births on crossed seams
    # (0,2) and (1,3). Compute the full four-site Born law directly.
    weak = [WEAK_UP, WEAK_DOWN]
    both = [i*SIZE+j for i in weak for j in weak]
    density = pair[np.ix_(both, both)]
    crossed = np.kron(density,density).reshape((2,)*8)
    crossed = crossed.transpose(0,2,1,3,4,6,5,7).reshape(16,16)
    largest = 0.
    data = []
    for meter in effects():
        local = [effect[np.ix_(weak,weak)] for effect in meter]
        flat = np.array([[np.trace(density @ np.kron(a,b)).real for b in local] for a in local])
        direct = np.empty((3,3,3,3))
        for i,j,k,l in product(range(3),repeat=4):
            matrix = np.kron(np.kron(local[i],local[j]),np.kron(local[k],local[l]))
            direct[i,j,k,l] = np.trace(crossed @ matrix).real
            largest = max(largest, abs(direct[i,j,k,l] - flat[i,k]*flat[j,l]))
        actual = direct.sum(axis=(1,3))
        unrelated = direct.sum(axis=(2,3))
        data.append({"partner_opposite":round(float(actual[0,2]+actual[2,0]),12),
                     "unrelated_opposite":round(float(unrelated[0,2]+unrelated[2,0]),12)})
    check(largest < 1e-12 and all(s == {"partner_opposite":1., "unrelated_opposite":.5} for s in data),
          "Generic detector disagrees with dense four-port calculation")
    return {"probabilities_checked":243, "maximum_difference_below":1e-12, "axes_X_Y_Z":data}


def release(folder, spec):
    archive = folder / spec["archive"]
    with np.load(archive, allow_pickle=False) as z:
        rows, graph, back = z["primary_rows"], z["neighbors"], z["reverse"]
    check(sha256(rows.tobytes()).hexdigest() == spec["primary_rows_sha256"], "Wrong material")
    for name, array in [("neighbors.u32", graph), ("reverse.u8", back)]:
        check(sha256(array.tobytes()).hexdigest() == spec["native_provenance"]["geometry_sha256"][name],
              "Wrong enrolled geometry")
    depth = rows[:, 8:14].copy().view("<u2")
    tape = []
    for site, neighbors in enumerate(graph):
        for slot, other in enumerate(neighbors):
            if other <= site or depth[site, slot] == 0:
                continue
            copy_slot = back[site, slot]
            reading = int(rows[site, 4+slot])
            opposite = int(rows[other, 4+copy_slot])
            check(graph[other, copy_slot] == site and depth[other, copy_slot] == depth[site, slot] and
                  opposite == ((reading & 0xf0) | ((reading & 3) << 2) | ((reading >> 2) & 3)),
                  "Disagreed primary receipt")
            tape.append((int(depth[site, slot]), site, int(other), reading))
    loads = rows[:, 0].copy()
    pairs, quiet_starts = [], []
    for clock, left, right, reading in sorted(tape):
        a, b = map(int, loads[[left, right]])
        check((a, b) == (reading & 3, (reading >> 2) & 3), "Primary measurement differs")
        born = {a,b} == {0,2}
        check(reading >> 4 == int(born), "Wrong coarse guard")
        remaining = (depth[left] > clock).sum(), (depth[right] > clock).sum()
        if born:
            pairs.append((left,right,*remaining))
            loads[[left,right]] = 1
        elif a == b == 1 and np.all(rows[[left,right],0] == 1) and min(remaining) > 0:
            quiet_starts.append((left,right))
    check(np.array_equal(loads, rows[:,1]), "Terminal loads disagree")
    return loads, np.array(pairs, dtype=int).reshape(-1,4), np.array(quiet_starts, dtype=int).reshape(-1,2)


def draw(probs, shape, rng):
    check(np.all(probs >= -1e-12) and np.isclose(probs.sum(), 1), "Invalid probabilities")
    cumulative = np.clip(probs.real, 0, None).cumsum()
    cumulative /= cumulative[-1]
    return np.searchsorted(cumulative, rng.random(shape), side="right")


def measure(loads, pairs, prep, meters, rng):
    # Different strict repairs have disjoint stocks. Their local projections
    # commute. Sampling a pair jointly implements the Born rule for two local
    # readings, with no shared cut-time detector choice or booked partner.
    signed = np.empty((len(loads), REPEATS), dtype=np.int8)
    born = np.zeros(len(loads), dtype=bool)
    born[pairs[:,:2]] = True
    for load_class in (0,1,2):
        subset = (loads == load_class) & ~born
        indices = np.flatnonzero(np.asarray(LOADS) == load_class)
        local = np.eye(SIZE)[:,indices]
        rho = local @ local.T / len(indices)
        prob = np.array([np.trace(rho @ m).real for m in meters])
        signed[subset] = draw(prob, (subset.sum(), REPEATS), rng) - 1
    prob = np.array([np.trace(prep @ np.kron(left,right)).real for left in meters for right in meters])
    sample = draw(prob, (len(pairs), REPEATS), rng)
    signed[pairs[:,0]], signed[pairs[:,1]] = sample // 3 - 1, sample % 3 - 1
    return signed


def compare(reads, pairs):
    values = (reads[pairs[:,0]] * reads[pairs[:,1]]).ravel()
    return [int(np.count_nonzero(values == sign)) for sign in (-1,0,1)]


def run(folder):
    manifest = json.loads((folder / "manifest.json").read_text())
    writes = channels()
    pair = writes[0,2]
    tensor = pair.reshape(SIZE,SIZE,SIZE,SIZE)
    uncorrelated = np.kron(np.trace(tensor,axis1=1,axis2=3), np.trace(tensor,axis1=0,axis2=2))
    result = []
    for spec in manifest["runs"]:
        loads, formed, held = release(folder,spec)
        later = formed[np.min(formed[:,2:],axis=1) > 0,:2]
        longest = formed[np.all(formed[:,2:] == 2,axis=1),:2]
        rng = np.random.default_rng(np.random.SeedSequence([SEED, spec["level"]]))
        population = {"level":spec["level"],"owners":len(loads),"seed":spec["seed"],
                      "primary_rows_sha256":spec["primary_rows_sha256"],"formed_pairs":len(formed),
                      "with_followups_at_each_end":len(later), "two_followups_each_end":len(longest),
                      "quiet_initial_unit_pairs_with_followups":len(held), "settings":{}}
        for axis, meter in zip("XYZ",effects()):
            public = measure(loads,formed,pair,meter,rng)
            control = measure(loads,formed,uncorrelated,meter,rng)
            population["settings"][axis] = {
                "all_station_readings_sha256":sha256(public.tobytes()).hexdigest(),
                "uncorrelated_control_sha256":sha256(control.tobytes()).hexdigest(),
                "later_formed":compare(public,later), "four_followups_formed":compare(public,longest),
                "four_followups_destroyed_correlation":compare(control,longest),
                "later_held":compare(public,held)}
        result.append(population)
    return {"readout_seed":SEED, "independent_releases_per_axis":REPEATS,
            "dense_four_site_validation":dense_check(pair),
            "joint_read_histogram_order":["opposite weak","outside weak on at least one stock","same weak"],
            "runs":result}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--runs",type=Path,default=RUNS)
    cli.add_argument("--verify",action="store_true")
    args = cli.parse_args()
    results = run(args.runs)
    if args.verify:
        check(results == json.loads((HERE/"free-meter.json").read_text()),"Meter replay differs")
    else:
        print(json.dumps(results,indent=2))
