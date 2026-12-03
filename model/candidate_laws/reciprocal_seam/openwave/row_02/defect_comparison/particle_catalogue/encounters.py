"""Catalogue two distinct repair-formed halves meeting at an enrolled primary service."""
import argparse
from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from ...common_port import DOUBLE, VACANT, strict_components
from ...herald import quiet_return
from ..catalogue import catalogue_inputs, seam_columns, sha256
from ..formation_work import ranks, require
from ..inverse_catalogue import material
from .transport_topology import reporting_mask


HERE = Path(__file__).resolve().parent
DEFAULT_EXPORT = HERE.parents[7] / "experiment-atlas" / "LSS" / "data"
COLUMNS = ["offset_a", "partner_a", "component_a", "rank_a", "slot_a",
           "offset_b", "partner_b", "component_b", "rank_b", "slot_b", "contact_rank", "kind",
           "birth_slot_a", "birth_slot_b", "partner_a_in_core", "partner_b_in_core"]


def birth(graph, rows, station):
    slots = rows[station, 3].astype(int)
    require((slots < 3) & (rows[station, 2] == 2), "Missing reported strict birth")
    peers = graph[station, slots]
    require(peers < len(rows), "A formed station's strict partner is absent from the buffer")
    back = rows[peers, 3].astype(int)
    require((back < 3) & (rows[peers, 2] == 2), "Strict party payload disagrees")
    require(graph[peers, back] == station, "Strict partners disagree")
    forward, reverse = rows[station, 4 + slots], rows[peers, 4 + back]
    require((forward >> 4 == 1) & (reverse >> 4 == 1) & (forward & 3 == reverse >> 2 & 3)
            & (forward >> 2 & 3 == reverse & 3) & (np.abs((forward & 3).astype(int) - (reverse & 3)) == 2),
            "Forming stocks or reciprocal contrast differ")
    require((rows[station, 1] == 1) & (rows[peers, 1] == 1), "Settle load differs")
    depths = ranks(rows[station])[np.arange(len(station)), slots]
    peer_depths = ranks(rows[peers])[np.arange(len(station)), back]
    require((depths > 0) & (depths < 65535) & (depths == peer_depths), "Birth ranks disagree")
    return peers, depths, slots


def census(board, cache, output):
    _, seam_path, hashes = catalogue_inputs(cache, board)
    graph, rows, keys = material(cache, board, hashes)
    core = reporting_mask(board, cache, graph, hashes)
    seams = seam_columns(seam_path)
    tags = np.full(len(rows), -1, dtype=np.int64)
    for col in ("first_offset", "second_offset"):
        offsets = seams[col]
        index = np.searchsorted(keys, offsets)
        require((index < len(keys)).all() and (keys[index] == offsets).all() and (tags[index] < 0).all(),
                "Missing or duplicate formation endpoint")
        tags[index] = seams["component_id"]
    halves = np.flatnonzero((core != 0) & (rows[:, 2] == 2))
    require(np.sum(tags[halves] >= 0) == 2 * len(seams["component_id"]), "Missing linked formed station")
    count = Counter()
    seen_directions = Counter()
    examples = {}
    records = []
    for start in range(0, len(halves), 65536):
        stations = halves[start:start + 65536]
        for slot in range(3):
            peers = graph[stations, slot]
            require(peers < len(rows), "Reporting station lacks an incident edge in the buffered material")
            mask = (core[peers] != 0) & (rows[peers, 2] == 2)
            a, b = stations[mask], peers[mask]
            if not len(a):
                continue
            reciprocal = graph[b] == a[:, None]
            require(reciprocal.sum(axis=1) == 1, "No unique reciprocal slot")
            back = reciprocal.argmax(axis=1)
            left, right = rows[a,4+slot], rows[b,4+back]
            require((left >> 4 == right >> 4) & (left & 3 == right >> 2 & 3) & (right & 3 == left >> 2 & 3),
                    "Facing ordinary service receipts disagree")
            depths = ranks(rows[a])[:,slot]
            require(ranks(rows[b])[np.arange(len(b)),back] == depths, "Facing service ranks disagree")
            voted = (rows[a,7] >> slot & 1) & (rows[b,7] >> back & 1)
            require(((left >> 4 != 3) == (voted != 0)) & ((depths > 0) == (voted != 0)),
                    "Incident enrollment and dependency ranks differ")
            # Outcome zero with two singles is exactly byte 5 on each end.
            read_as_two_singles = left == 5
            a_peer, a_birth, a_slot = birth(graph, rows, a)
            b_peer, b_birth, b_slot = birth(graph, rows, b)
            after_distinct_births = (voted != 0) & (a_peer != b) & (a_birth < depths) & (b_birth < depths)
            require(after_distinct_births == read_as_two_singles, "Chronology and independent two-single receipt differ")
            seen_directions["both"] += int(after_distinct_births.sum())
            keep = np.flatnonzero(after_distinct_births & (keys[a] < keys[b]))
            require((a_peer[keep] != b_peer[keep]) & (a_peer[keep] != b[keep]) & (b_peer[keep] != a[keep]),
                    "Encounter does not involve four distinct stations")
            for i in keep:
                ca, cb = int(tags[a[i]]), int(tags[b[i]])
                kind = ("incomplete" if min(ca, cb) < 0 else "same" if ca == cb else "different")
                entry = [int(keys[a[i]]), int(keys[a_peer[i]]), ca if ca >= 0 else None, int(a_birth[i]), slot,
                         int(keys[b[i]]), int(keys[b_peer[i]]), cb if cb >= 0 else None, int(b_birth[i]), int(back[i]),
                         int(depths[i]), kind, int(a_slot[i]), int(b_slot[i]), bool(core[a_peer[i]]), bool(core[b_peer[i]])]
                count[kind] += 1
                records.append(entry)
    records.sort(key=lambda row:(row[0],row[5]))
    require(all((a[0],a[5]) != (b[0],b[5]) for a,b in zip(records,records[1:])), "Duplicate encounter")
    require(seen_directions["both"] == 2 * len(records), "Every contact must have two reciprocal sightings")
    for record in records:
        examples.setdefault(record[11], dict(zip(COLUMNS,record)))
    path = output / ("encounters-" + board + ".json.gz")
    with path.open("wb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0,compresslevel=8) as packed:
        packed.write(json.dumps({"columns": COLUMNS, "rows": records}, separators=(",", ":")).encode())
    return {"reporting_formed_halves":len(halves),"mutual_services":len(records),
            "corroborating_endpoint_receipts":seen_directions["both"],
            "by_kind":dict(sorted(count.items())), "examples":examples,
            "file":path.name, "sha256":sha256(path), "input_sha256":hashes}


def weak_pair(orientation):
    columns = strict_components(*orientation)
    return sum((component * component.H for component in columns.values()), sp.zeros(4))


def laws():
    singlet = sp.Matrix([0,1,-1,0])/sp.sqrt(2)
    formed = weak_pair((DOUBLE,VACANT))
    require(formed == singlet*singlet.H == weak_pair((VACANT,DOUBLE)), "Strict orientations disagree")
    require(quiet_return() == 47, "Native write, quiet guard and unwrite fail the proved identity")
    x, z, unit = sp.Matrix([[0,1],[1,0]]), sp.diag(1,-1), sp.eye(2)
    axes = {"X":x, "Z":z}
    # Factor order A, A', B, B' where A and B meet, and primes stay remote.
    baseline = sp.kronecker_product(formed,formed)
    # Fresh double/vacancy control replaces facing stocks, leaving the two old
    # remote marginals maximally mixed. Order the new singlet factors A,B.
    new = sp.kronecker_product(formed,unit/2,unit/2)
    swap = [int(f"{a}{b}{ap}{bp}",2) for a,ap,b,bp in product((0,1),repeat=4)]
    fresh_control = new.extract(swap,swap)
    output = {}
    for operation,state in (("service",baseline),("withhold",baseline),("strict_control",fresh_control)):
        require(sp.trace(state) == 1, "Four-stock preparation is unnormalized")
        for pair,station in (("original",1),("encounter",2)):
            for l_axis,r_axis in product(axes,repeat=2):
                weights = []
                for s,t in product((1,-1),repeat=2):
                    effects = [unit,unit,unit,unit]
                    effects[0] = (unit+s*axes[l_axis])/2
                    effects[station] = (unit+t*axes[r_axis])/2
                    weights.append(sp.trace(state * sp.kronecker_product(*effects)))
                require(sum(weights) == 1 and sum(weights[:2]) == sp.S.Half and sum(weights[::2]) == sp.S.Half,
                        "Detector law or single-end marginal differs")
                correlated = ((operation == "strict_control") == (pair == "encounter")) and l_axis == r_axis
                expected = [0,sp.S.Half,sp.S.Half,0] if correlated else [sp.Rational(1,4)]*4
                require(weights == expected, "Explicit four-stock readout disagrees with product/singlet law")
                output["/".join((operation,pair,l_axis,r_axis))] = list(map(float,weights))
    return {"schema":"oph.reciprocal-seam.collision-laws.v1", "law":"Reciprocal Seam v3",
            "outcome_order":["++","+-","-+","--"], "quiet_identity_columns":47,
            "meaning":{"original":"Read meeting half A and its initial remote partner A′.",
                       "encounter":"Read the two facing stations A and B.",
                       "service":"Ordinary enrolled quiet contact on two singles. The complete primary return is the identity.",
                       "withhold":"Withhold the facing service on an otherwise identical pair preparation.",
                       "strict_control":"On a fresh matched replica replace both facing stocks with double and vacancy and retain the remote marginals. The native strict write forms a new singlet across the facing stations."},
            "scope":"Exact corrected X/Z readout on controlled replicas of two initially separate sharp strict births. Recorded encounters locate the qualifying material service. The additional analyzers were evaluated on replicas.",
            "laws":output}


def produce(args, output):
    output.mkdir(parents=True,exist_ok=True)
    boards = {b:census(b,cache,output) for b,cache in (("l13",args.level13_cache),("l202",args.level202_cache))}
    laws_path = output/"collision-laws.json"
    laws_path.write_text(json.dumps(laws(),indent=2,ensure_ascii=False)+"\n")
    report = {"law":"Reciprocal Seam v3","scope":"Both facing stations inside reporting core. Strict origins checked at both ends against buffered material. An unknown complete-footprint ID is null. Quiet service counted once by lower facing address.",
              "rank":"Native Book dependency depth. Both births strictly precede the mutual contact at both stations.",
              "slot":"slot_a and slot_b are the facing ports. birth_slot_a and birth_slot_b point to their formation partners.",
              "boards":boards,"collision_laws_sha256":sha256(laws_path)}
    (output/"encounter-audit.json").write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level13-cache",type=Path,required=True)
    parser.add_argument("--level202-cache",type=Path,required=True)
    parser.add_argument("--output",type=Path,default=DEFAULT_EXPORT)
    parser.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    if args.verify:
        with TemporaryDirectory() as tmp:
            path = Path(tmp)
            produce(args,path)
            for file in path.iterdir():
                require(sha256(file) == sha256(args.output/file.name), f"{file.name} differs")
            require(sha256(path/"encounter-audit.json")==sha256(HERE/"encounter-audit.json"),"Research receipt differs")
        print("Verified every mutual ordinary encounter and all 24 four-stock comparison settings.")
    else:
        produce(args,args.output)
        (HERE/"encounter-audit.json").write_bytes((args.output/"encounter-audit.json").read_bytes())
