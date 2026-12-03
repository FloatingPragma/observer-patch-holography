"""Compare successive, reciprocally verified material observations across sphere levels."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...observer_tests.geometry.matched_material_disk import CENTER, RADIUS, read_shard, verify_file


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "runs"


def require(test, reason):
    if not test:
        raise ValueError(reason)


def disk(graph, center, core=None):
    seen = {center}
    frontier = np.array([center])
    shells = [frontier]
    for _ in range(RADIUS):
        peers = np.unique(graph[frontier])
        require(peers.max() < len(graph), "Disk crosses a missing archive entry")
        if core is not None:
            require(np.all(core[peers] == 1), "Disk includes a nonreporting station")
        frontier = np.array([int(p) for p in peers if int(p) not in seen], dtype=int)
        seen.update(map(int, frontier))
        shells.append(frontier)
    return np.concatenate(shells), np.repeat(np.arange(len(shells)), [len(s) for s in shells])


def measurements(ids, graph, rows, core=None):
    """Recover rank, readings and local formation from two observers on every enrolled seam."""
    peers = graph[ids]
    require(peers.max() < len(graph), "A receipt partner lies outside the archive")
    if core is not None:
        require(np.all(core[peers]), "A receipt partner lies outside the certified core")
    paired = graph[peers] == ids[:, None, None]
    require(np.all(paired.sum(axis=2) == 1), "Seam lacks a unique return gateway")
    back = paired.argmax(axis=2)
    own_records = rows[ids]
    peer_records = rows[peers]
    own_depth = own_records[:, 8:14].copy().view("<u2")
    peer_depth = peer_records[:, :, 8:14].copy().view("<u2")
    same_depth = np.take_along_axis(peer_depth, back[:, :, None], axis=2)[:, :, 0]
    recorded = own_records[:, 4:7]
    remote = np.take_along_axis(peer_records[:, :, 4:7], back[:, :, None], axis=2)[:, :, 0]
    enrolled = own_depth != 0
    votes = ((own_records[:, 7, None] >> np.arange(3)) & (peer_records[:, :, 7] >> back) & 1).astype(bool)
    require(np.array_equal(own_depth, same_depth) and np.array_equal(enrolled, votes),
            "Contact order or mutual enrollment disagrees")
    require(np.array_equal(enrolled, (recorded >> 4) != 3), "Wrong enrolled service")
    require(np.array_equal((remote & 3)[enrolled], ((recorded >> 2) & 3)[enrolled])
            and np.array_equal(((remote >> 2) & 3)[enrolled], (recorded & 3)[enrolled])
            and np.array_equal((remote >> 4)[enrolled], (recorded >> 4)[enrolled]),
            "Endpoint observers disagree on the load or the repair")

    cohort = enrolled.all(axis=1)
    chronology = np.argsort(own_depth[cohort], axis=1)
    require(np.all(np.diff(np.take_along_axis(own_depth[cohort].astype(int), chronology, axis=1)) > 0),
            "Tied local service order")
    ordered = np.take_along_axis(recorded[cohort], chronology, axis=1)
    own, other, strict = ordered & 3, (ordered >> 2) & 3, (ordered >> 4) == 1
    require(np.all((own <= 2) & (other <= 2)) and np.array_equal(strict, np.abs(own.astype(int)-other) == 2),
            "Repair inconsistent with paired readings")
    require(np.array_equal(own[:, 1:], np.where(strict[:, :-1], 1, own[:, :-1])),
            "Later independent peer did not confirm previous local repair")

    # For each partner, find its own first accepted contact. Verify that first
    # reading against the other party, even when that witness is outside our disk.
    station = peers[cohort]
    first_slot = np.argmin(np.where(peer_depth[cohort] != 0, peer_depth[cohort], 65535), axis=2)
    first_record = np.take_along_axis(peer_records[cohort, :, 4:7], first_slot[:, :, None], axis=2)[:, :, 0]
    require(np.all((first_record >> 4) < 2), "A partner has no first shared read")
    witnesses = np.take_along_axis(graph[station], first_slot[:, :, None], axis=2)[:, :, 0]
    require(np.all(witnesses < len(graph)), "Unverified initial peer witness")
    if core is not None:
        require(np.all(core[witnesses]), "Uncertified initial peer witness")
    reciprocal = graph[witnesses] == station[:, :, None]
    require(np.all(reciprocal.sum(axis=2) == 1), "Missing initial peer reciprocal")
    witness_record = np.take_along_axis(rows[witnesses, 4:7], reciprocal.argmax(axis=2)[:, :, None], axis=2)[:, :, 0]
    require(np.array_equal(first_record, (witness_record & 240) | ((witness_record & 3) << 2) | ((witness_record >> 2) & 3)),
            "Initial peer-witness disagreement")
    first_partner = np.take_along_axis(first_record & 3, chronology, axis=1)
    require(np.all((other == first_partner) | (other == 1)), "Unexpected change in partner readings")
    return cohort, own, other, first_partner, strict


def summarize(own, other, first_partner, strict):
    candidates = np.abs(own[:, :1].astype(int) - first_partner) == 2
    stages = []
    for t in range(3):
        missing = candidates[:, t] & ~strict[:, t]
        missing_home = (own[:, t] == 1) & missing
        missing_peer = (other[:, t] == 1) & missing
        require(np.array_equal(missing, missing_home | missing_peer) and not np.any(strict[:, t] & ~candidates[:, t]),
                "Unaccounted lost or acquired reaction")
        counts = np.bincount(own[:, t], minlength=3).tolist()
        stages.append({"accepted_local_contact": t+1, "vacant_single_double": counts,
                       "nonunit_fraction": round((counts[0]+counts[2])/len(own), 6),
                       "strict_contacts": int(strict[:, t].sum()),
                       "partners_initially_opposite": int(candidates[:, t].sum()),
                       "lost_opportunities_home_only_peer_only_both": [int((missing_home & ~missing_peer).sum()),
                            int((~missing_home & missing_peer).sum()), int((missing_home & missing_peer).sum())]})
    # A cyclic permutation applied independently in expectation to each full
    # trajectory preserves all of its exact readings, but makes the expected
    # first-minus-third excess zero algebraically.
    trajectories = np.bincount(9*own[:, 0] + 3*own[:, 1] + own[:, 2], minlength=27)
    panel = {"same_three_contact_observers":len(own), "sequence":stages,
             "observed_sequences":{f"{i//9},{i//3%3},{i%3}":int(v) for i,v in enumerate(trajectories) if v},
             "first_minus_third_nonunit_fraction":round(stages[0]["nonunit_fraction"]-stages[2]["nonunit_fraction"], 6),
             "cyclic_order_control_expected_first_minus_third":0}
    return panel


def scan(ids, radii, graph, rows, core=None):
    cohort, own, other, first_partner, strict = measurements(ids, graph, rows, core)
    arrays = own, other, first_partner, strict
    signatures = np.column_stack(arrays).astype(np.uint8)
    out = {"stations":len(ids), "panel":summarize(*arrays),
           "ordered_readout_sha256":sha256(signatures.tobytes()).hexdigest()}
    if radii is not None:
        shells = radii[cohort]
        out["disjoint_annuli_in_gateway_hops"] = {
            f"{lo}-{hi}":summarize(*(a[(shells >= lo) & (shells <= hi)] for a in arrays))
            for lo,hi in ((0,64),(65,128),(129,RADIUS))}
    return out


def mapped(folder, pins, n, extended=False):
    spec = {"neighbors.u32":("<u4",(n,3)), "rows.u8":("u1",(n,48))}
    if extended:
        spec["core-mask.u8"] = "u1",(n,)
    answer = {}
    for name,(dtype,shape) in spec.items():
        verify_file(folder/name,pins[name])
        answer[name] = np.memmap(folder/name,mode="r",dtype=dtype,shape=shape)
    return answer


def run(level10, level13, level202):
    results = {}
    for spec in json.loads((RUNS/"manifest.json").read_text())["runs"]:
        path = RUNS/spec["archive"]
        verify_file(path, spec["archive_sha256"])
        with np.load(path) as bundle:
            graph,rows = bundle["neighbors"],bundle["primary_rows"]
        results[str(spec["level"])] = {"domain":"complete sphere", "seed":spec["seed"],"archive_sha256":spec["archive_sha256"],
                                      **scan(np.arange(len(graph)),None,graph,rows)}
    small = json.loads((RUNS/"level10-all-observers-prefix.json").read_text())
    pins = small["base_input_sha256"]
    data = mapped(level10,pins,small["owners"])
    graph,rows = data["neighbors.u32"], data["rows.u8"]
    ids,radii = disk(graph,CENTER)
    results["10"] = {"domain":"radius-256 interior", "receiver":str(CENTER), "seed":small["seed"],
                     "inputs":{name:pins[name] for name in data}, **scan(ids,radii,graph,rows)}
    identity = json.loads((RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json").read_text())
    manifest_path = level13/"manifest.json"
    verify_file(manifest_path,identity["archived_manifest_sha256"])
    manifest = json.loads(manifest_path.read_text())
    require(identity["passed"] and identity["owners_compared_exhaustively"] == 20*4**13
            and small["seed"] == identity["seed"] == manifest["provenance"]["seed"], "Wrong material identity")
    entry = manifest["shards"][0]
    graph,rows = read_shard(level13/entry["path"],entry)
    ids13,radii13 = disk(graph,CENTER)
    require(np.array_equal(ids13,ids) and np.array_equal(radii,radii13), "Unmatched native addresses")
    results["13"] = {"domain":"radius-256 interior of complete sphere", "receiver":str(CENTER), "seed":identity["seed"],
                     "inputs":{"shard":entry["sha256"],"manifest":identity["archived_manifest_sha256"]},
                     **scan(ids13,radii13,graph,rows)}
    require(results["10"]["ordered_readout_sha256"] == results["13"]["ordered_readout_sha256"],
            "Size control did not reproduce individual observations")
    receipt = json.loads((RUNS/"level202-r3000/level202-central.json").read_text())
    pins = receipt["inputs_sha256"]
    verify_file(level202/"geometry.json", pins["geometry.json"])
    center = json.loads((level202/"geometry.json").read_text())["center_index"]
    data = mapped(level202,pins,receipt["buffered_owners"],extended=True)
    graph,rows,core = data["neighbors.u32"],data["rows.u8"],data["core-mask.u8"]
    ids,radii = disk(graph,center,core)
    results["202"] = {"domain":"radius-256 disk within certified core","receiver":receipt["observer_native_address"],
                      "seed":receipt["base_seed"],"inputs":{name:pins[name] for name in (*data,"geometry.json")},
                      **scan(ids,radii,graph,rows,core)}
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level10_material",type=Path)
    cli.add_argument("level13_release",type=Path)
    cli.add_argument("level202_material",type=Path)
    cli.add_argument("--verify",action="store_true")
    args = cli.parse_args()
    record = run(args.level10_material,args.level13_release,args.level202_material)
    rendered = json.dumps(record,indent=2) + "\n"
    if args.verify:
        require(rendered == (HERE/"results.json").read_text(),"Receipt mismatch")
    else:
        print(rendered,end="")
