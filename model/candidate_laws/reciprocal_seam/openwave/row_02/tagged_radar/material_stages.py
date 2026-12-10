"""Read native material contacts first, then use each recorded stage on a fresh optical calibration."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from . import measure as m

BOOK = """
import {nativeRegion, settle} from './docs/LSS/native-settlement.js';
const r = nativeRegion({level:Number(process.argv[1]),seed:'2026120113'}), b = settle(r);
const names = ['home','load','words','ranks'];
console.log(JSON.stringify(Object.fromEntries(names.map(k=>[k,Array.from(b[k])]))));
"""


def local_strip(owner, graph, reverse, rows, field, depths):
    """Read the named owner's complete local order and the reciprocal words at every enrolled peer."""
    pair = [int(rows[owner, 0]), int(field[owner, 5])]
    stages = [{"kind": "home", "pointer": pair.copy()}]
    for s in np.argsort(depths[owner]):
        rank = int(depths[owner, s])
        if rank == 0:
            continue
        peer = int(graph[owner, s])
        t = int(reverse[owner, s])
        assert int(graph[peer, t]) == owner and int(depths[peer, t]) == rank
        word, other = int(rows[owner, 4+s]), int(rows[peer, 4+t])
        before, peer_before = word & 3, (word >> 2) & 3
        assert pair[0] == before and (other & 3, (other >> 2) & 3) == (peer_before, before)
        strict = abs(before - peer_before) == 2
        assert word >> 4 == other >> 4 == int(strict)
        current = int(field[owner, s])
        assert current == -int(field[peer, t]) and current != -128
        if strict:
            initial = (6 if before else 0, 6 if peer_before else 0)
            compatible = {m.CHARGE_THIRDS[k.left] for k in m.repair_terms(*initial) if k.flux == current}
            assert compatible == {pair[1] + current}
        else:
            assert current == 0
        updated = [1 if strict else before, pair[1] + current]
        stages.append({"kind": "strict" if strict else "quiet", "peer": peer, "rank": rank,
            "word_pair": [word, other], "outward_change_thirds": [current,-current],
            "incoming_pointer": pair.copy(), "pointer": updated})
        pair = updated
    assert pair == [int(rows[owner, 1]), int(field[owner, 6])]
    return stages


def acquire(level, receiver, ldc):
    folder = ldc / "science/sphere_light"
    sys.path.insert(0, str(folder))
    import chart as charts
    import light

    archive = m.RER / m.archives.RUNS / f"level{level}-seed{m.SEED}.npz"
    with np.load(archive, allow_pickle=False) as data:
        graph, reverse, rows, field = (data[k] for k in ("neighbors", "reverse", "primary_rows", "electric"))
    depths = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    book = json.loads(subprocess.check_output(["node","--input-type=module","-e",BOOK,str(level)], cwd=ldc))
    for k, data in (("words",rows[:,4:7]),("ranks",depths),("home",rows[:,0]),("load",rows[:,1])):
        np.testing.assert_array_equal(np.reshape(book[k],data.shape),data)
    strips = [local_strip(a, graph, reverse, rows, field, depths) for a in range(len(graph))]
    births = {}
    for a, strip in enumerate(strips):
        for i, r in enumerate(strip):
            if r["kind"] == "strict" and m.tagged(r["pointer"]):
                births[a] = len(strip) - i - 1
    witness = 25 if level == 1 else min(a for a,n in births.items() if n >= 2)
    partner = next(r["peer"] for r in strips[witness] if r["kind"] == "strict")
    wiring = charts.load_wiring(subprocess.check_output(["node",str(folder/"export_wiring.mjs"),str(level)]))
    for k,record in zip(("peers","back","enrolled"),m.archives.archive(level)):
        np.testing.assert_array_equal(wiring[k],record)
    chart = charts.build(wiring)
    stepper = light.Stepper(chart)
    # A fresh matched observation for each material stage. No alignment of clocks across cuts.
    probe_records = []
    for r in strips[witness]:
        gates = [witness] if m.tagged(r["pointer"]) else []
        _, obs = m.challenge(stepper,chart,(np.zeros(chart.S),np.zeros(chart.F)),receiver,gates,1,0)
        assert (obs["elapsed"] is not None) == bool(gates)
        probe_records.append({"material_cut": r.get("rank","home"), "fresh_gate_input":r["pointer"],
                              "receiver": receiver, "calibration":obs})
    return {"level":level,"archive_sha256":hashlib.sha256(archive.read_bytes()).hexdigest(),
            "all_owner_strips_checked":len(strips),
            "charged_birth_ends":len(births),
            "charged_ends_with_two_later_contacts":sum(n>=2 for n in births.values()),
            "target":witness,"target_complete_local_order":strips[witness],
            "birth_partner":partner,"partner_complete_local_order":strips[partner],
            "fresh_optical_comparisons":probe_records}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ldc",type=Path,default=m.RER.parent/"large-defect-collider")
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    out={"release":"20261203-electric-seams-v1","seed":m.SEED,"electric_shot":0,
         "release_manifest_sha256":hashlib.sha256((m.RER/m.archives.RUNS/"manifest.json").read_bytes()).hexdigest(),
         "gate_units":["stock load","charge in thirds of e"],
         "scope":"Native material stages in each owner's contact order. Each stage separately drives the same fixed-mount optical calibration on a fresh zero-difference probe preparation.",
         "spheres":[acquire(level,40,args.ldc.resolve()) for level in (1,2)]}
    path=m.HERE/"material-stages.json"
    if args.write:
        path.write_text(json.dumps(out,indent=2)+"\n")
    elif out != json.loads(path.read_text()):
        raise ValueError("Stage replay differs")
    for r in out["spheres"]:
        print(r["level"],r["target"],[(k["material_cut"],k["fresh_gate_input"],k["calibration"]["elapsed"]) for k in r["fresh_optical_comparisons"]])


if __name__=="__main__":
    main()
