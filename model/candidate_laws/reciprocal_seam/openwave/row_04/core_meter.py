"""Fresh blind local weak measurements on a fixed Level 202 source neighbourhood."""

import argparse
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

from .free_meter import HERE, REPEATS, RUNS, SEED, SIZE, channels, check, compare, dense_check, effects, measure
from .outside_readers import open_records

RADIUS = 64


def run(folder):
    receipt = json.loads((RUNS / "level202-r3000/level202-central.json").read_text())
    arrays, pins = open_records(folder, receipt)
    with (folder / "keys.u64").open("rb") as source:
        pins["keys.u64"] = file_digest(source,"sha256").hexdigest()
    check(pins["keys.u64"] == receipt["inputs_sha256"]["keys.u64"], "Native address mismatch")
    keys = np.memmap(folder / "keys.u64", dtype="<u8", mode="r")
    rows, graph, reverse, core = [arrays[name] for name in ("rows.u8","neighbors.u32","reverse.u8","core-mask.u8")]
    address = int(receipt["observer_native_address"]) - int(receipt["key_offset_base"])
    center = int(np.searchsorted(keys, address))
    check(keys[center] == address, "Missing named central observer")
    owners, frontier = {center}, {center}
    for _ in range(RADIUS):
        next_sites = {int(peer) for owner in frontier for peer in graph[owner]}
        check(all(peer < len(rows) and core[peer] for peer in next_sites), "Interior radius left safe zone")
        frontier = next_sites - owners
        owners.update(frontier)
    def history(owner):
        row = rows[owner]
        depths = list(map(int,row[8:14].copy().view("<u2")))
        ordered = []
        for slot, depth in enumerate(depths):
            peer = int(graph[owner,slot])
            check(peer < len(rows) and core[peer] and depth != 65535, "Contact outside the core")
            back = int(reverse[owner,slot])
            stamp = int(rows[peer,8+2*back]) + 256*int(rows[peer,9+2*back])
            word = int(row[4+slot])
            kind, own, other = word >> 4, word & 3, (word >> 2) & 3
            check(graph[peer,back] == owner and stamp == depth and
                  int(rows[peer,4+back]) == (kind << 4 | own << 2 | other),"Contradictory pair copies")
            if depth:
                ordered.append((depth,peer,own,other,kind))
        ordered.sort()
        initial = ordered[0][2] if ordered else int(row[0])
        check(initial == int(row[0]),"First enrolled reading differs from preparation")
        val = initial
        formed = None
        for dep,peer,a,b,kind in ordered:
            check(val == a and int({a,b} == {0,2}) == kind,"Mismatch in sharp evolution")
            if kind == 1:
                check(formed is None,"Stock formed twice")
                val, formed = 1, (dep,peer)
        check(val == int(row[1]),"Agreed sharp values fail to reproduce cut")
        return initial, val, formed, ordered
    books = {owner:history(owner) for owner in owners}
    # Add remote partners only to contract their birth channels. The declared
    # detector population, correlations and digests use the fixed ball.
    for owner in sorted(owners):
        formed = books[owner][2]
        if formed and formed[1] not in books:
            books[formed[1]] = history(formed[1])
    stations = sorted(books)
    index = {owner:i for i,owner in enumerate(stations)}
    local = np.array([index[owner] for owner in sorted(owners)])
    loads = np.array([books[s][1] for s in stations])
    formed_pairs, later_pairs, longest, held_pairs = [], [], [], []
    for left in stations:
        birth = books[left][2]
        if birth and left < birth[1]:
            depth,right = birth
            check(books[right][2] == (depth,left),"Broken birth comparison")
            positions = [index[left], index[right]]
            formed_pairs.append(positions)
            if left in owners and right in owners:
                follow = [sum(d > depth for d,*_ in books[s][3]) for s in (left,right)]
                if min(follow) > 0:
                    later_pairs.append(positions)
                if min(follow) == 2:
                    longest.append(positions)
        if left in owners and books[left][0] == 1:
            for d,right,a,b,kind in books[left][3]:
                if left < right and right in owners and books[right][0] == 1 and a == b == 1 and kind == 0:
                    if all(any(stamp > d for stamp,*_ in books[s][3]) for s in (left,right)):
                        held_pairs.append([index[left],index[right]])
    groups = [np.array(lst,dtype=int).reshape(-1,2) for lst in (formed_pairs,later_pairs,longest,held_pairs)]
    births,later,long,held = groups
    birth = channels()[0,2]
    t = birth.reshape(SIZE,SIZE,SIZE,SIZE)
    control = np.kron(np.trace(t,axis1=1,axis2=3),np.trace(t,axis1=0,axis2=2))
    rng = np.random.default_rng(np.random.SeedSequence([SEED,202]))
    settings = {}
    for axis,meter in zip("XYZ",effects()):
        read = measure(loads,births,birth,meter,rng)
        sham = measure(loads,births,control,meter,rng)
        settings[axis] = {"all_ball_readings_sha256":sha256(read[local].tobytes()).hexdigest(),
                          "sham_ball_readings_sha256":sha256(sham[local].tobytes()).hexdigest(),
                          "formed_with_followups":compare(read,later),"four_followups_formed":compare(read,long),
                          "four_followups_destroyed_correlation":compare(sham,long),"held_with_followups":compare(read,held)}
    return {"release":receipt["release"],"level":202,"source_seed":receipt["base_seed"],
            "center":receipt["observer_native_address"],"geometry_radius":RADIUS,"measured_sites":len(owners),
            "internal_formation_count":sum(books[s][2] is not None and books[s][2][1] in owners for s in owners)//2,
            "followed_formed_pairs":len(later),"four_followups_formed_pairs":len(long),
            "held_pairs_with_followups":len(held),"inputs_sha256":pins,"readout_seed":SEED,
            "independent_releases_per_axis":REPEATS,"settings":settings,"dense_four_site_validation":dense_check(birth)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material",type=Path)
    cli.add_argument("--verify",action="store_true")
    args = cli.parse_args()
    result = run(args.material)
    if args.verify:
        check(result == json.loads((HERE/"core-meter.json").read_text()),"Core assay differs")
    else:
        print(json.dumps(result,indent=2))
