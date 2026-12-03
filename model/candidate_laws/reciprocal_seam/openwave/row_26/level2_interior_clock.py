"""Local range-location and an added stationary relay hand on the four Level 2 source arms.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
from ..row_28.waist_test.measure import clock_panel
from .overlap_lens import BUNDLE, ENTROPY, RUNS, expand
from .regional_ranging import tag_instrument

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "level2-interior-clock.json"
SOURCE = HERE / "level2-clock-rows.npz"
OWNER = 13


def acquire(spec, resource, table):
    with TemporaryDirectory() as folder:
        work = Path(folder)
        native = NativePreparation(work, table or build_table(work), level=2, seed=spec["seed"], release="20261201-coupled-v2")
        if not np.array_equal(resource["primary_rows"], native.untreated):
            raise ValueError("Material baseline differs")
        arms = []
        for bits in product((0,1),repeat=2):
            settings = {}
            for (left,right), bit in zip(spec["seams"],bits,strict=True):
                settings[left],settings[right] = (2*bit,-1,-1,-1),(2*(1-bit),-1,-1,-1)
            arms.append(native.run(settings))
    np.savez_compressed(SOURCE, rows=np.array(arms))


def edges_for(arm, graph, anchors, visible, starts):
    close,_ = tag_instrument(graph,arm)
    edges = {}
    for i in anchors:
        for j in visible:
            if i == j or (j in anchors and j < i):
                continue
            f = close((j,),center=i,launch=starts[i])
            if f is None or f <= 0:
                continue
            if f == close((i,),center=j,launch=starts[j]):
                edges[tuple(sorted((i,j)))] = f   # twice the inferred range
    return edges


def census(vertices, stations, edges, booked):
    counts, examples = Counter(), []
    nearest = None
    dim = len(vertices[0])-1
    def side(i,j):
        return edges[tuple(sorted((i,j)))]
    for base in vertices:
        if not all(tuple(sorted(e)) in edges for e in combinations(base,2)):
            continue
        O, *rim = base
        radii2 = [side(O,i)**2 for i in rim]
        gram = sp.Matrix(dim,dim,lambda i,j:2*radii2[i] if i==j else
                         radii2[i]+radii2[j]-side(rim[i],rim[j])**2)
        if any(gram[:i,:i].det() <= 0 for i in range(1,dim+1)):
            continue
        determinant, adjugate = int(gram.det()), np.array(gram.adjugate(),dtype=np.int64)
        counts["positive_simplex_bases"] += 1
        for u in stations:
            if u in base or not all(tuple(sorted((u,i))) in edges for i in base):
                continue
            anchor2 = side(O,u)**2
            rhs = np.array([s + anchor2-side(j,u)**2 for s,j in zip(radii2,rim,strict=True)],dtype=np.int64)
            bary = adjugate @ rhs
            residual = int(2*determinant*anchor2 - rhs @ bary)
            weights = [determinant-int(bary.sum()), *map(int,bary)]
            counts["complete_range_assignments"] += 1
            # Before classifying the exact fit, find a booked station whose
            # orthogonal projection is safely inside. Keep the simplex sides fixed,
            # and compute how far each other station range must move for this projection.
            if u in booked and min(weights)*10 >= determinant:
                measured = np.array([side(v,u)/2 for v in base])
                projected_squared = measured**2 - residual/(8*determinant)
                if (projected_squared > 0).all():
                    projected = np.sqrt(projected_squared)
                    error = max(abs(projected-measured))
                    if nearest is None or error < nearest[0]:
                        nearest = (error, {"stations":list(base),"relay":u,
                            "strict_interior_weights":[str(sp.Rational(n,determinant)) for n in weights],
                            "measured_half_returns":measured.tolist(),
                            "proposed_projected_lengths":np.round(projected,9).tolist(),
                            "largest_change_for_this_fixed_projection":round(float(error),9)})
            if residual != 0:
                counts["off_hull_or_inconsistent"] += 1
            elif min(weights) <= 0:
                counts["on_boundary_or_outside"] += 1
            else:
                counts["strict_interior"] += 1
                counts["interior_with_booked_hand"] += u in booked
                if len(examples) < 3:
                    examples.append({"base":list(base),"interior_owner":u,
                        "weights":[str(sp.Rational(n,determinant)) for n in weights],
                        "has_booked_terminal_hand": u in booked})
    return {k:counts[k] for k in ("positive_simplex_bases","complete_range_assignments",
                "off_hull_or_inconsistent","on_boundary_or_outside","strict_interior",
                "interior_with_booked_hand")} | {"examples":examples,
                "closest_booked_projection_with_all_weights_at_least_one_tenth": nearest[1] if nearest else None}


def run(acquire_rows,table):
    receipt = json.loads(ENTROPY.read_text())
    spec = next(item for item in receipt["full_spheres"] if item["level"] == 2)
    path = RUNS / f'level2-seed{spec["seed"]}.npz'
    digest = lambda p: sha256(p.read_bytes()).hexdigest()
    if digest(path) != receipt["inputs_sha256"]["v3/runs/"+path.name] or spec["observer"] != OWNER:
        raise ValueError("Level 2 source identity differs")
    with np.load(path,allow_pickle=False) as resource, np.load(BUNDLE,allow_pickle=False) as saved:
        if acquire_rows:
            acquire(spec,resource,table)
        graph, baseline = resource["neighbors"],resource["first_receipts"]
        arms = [expand(baseline,own) for own in saved["self_2"]]
        if [sha256(arm.tobytes()).hexdigest() for arm in arms] != list(saved["digests_2"]):
            raise ValueError("Native four-arm journals differ")
        with np.load(SOURCE,allow_pickle=False) as archive:
            material = archive["rows"]
        if not np.array_equal(material[:,:,0],saved["self_2"]):
            raise ValueError("Journal and clock preparations differ")
        booked = set(np.flatnonzero(np.all(material[:,:,22]==1,axis=0)).tolist())
        arrivals = {i:int(x)>>4 for i,x in enumerate(baseline[:,OWNER]) if x != 65535}
        anchors = sorted(i for i,k in arrivals.items() if k <= 3)
        candidate = sorted(arrivals)
        panels = {}
        for launch,starts in (("at_tag",arrivals),("version_zero",dict.fromkeys(candidate,0))):
            runs = [edges_for(arm,graph,anchors,candidate,starts) for arm in arms]
            if any(other != runs[0] for other in runs[1:]):
                raise ValueError("Ranges differ by source word")
            panels[launch] = {"reciprocal_edges":len(runs[0])}
            for count,name in ((3,"faces"),(4,"tetrahedra")):
                panels[launch][name] = census(list(combinations(anchors,count)),candidate,runs[0],booked)
        # Select a relay by enrollment and observed arrival before reading its new hand.
        relay = next(i for i in anchors if i in booked and i != OWNER)
        versions = sorted(set((int(x)>>4) for x in baseline[relay] if x != 65535))
        if versions != list(range(versions[-1]+1)):
            raise ValueError("Relay lacks a contiguous locally released history")
        hand = clock_panel(versions[-1],202612020268)
        if not np.array_equal(np.rint(hand["measured_pulse_equivalents"]), versions):
            raise ValueError("Added local hand missed a productive-version appointment")
        return {"source_reader":OWNER,"source_seams":spec["seams"],"resource_sha256":digest(path),
                "native_clock_rows_sha256":digest(SOURCE),"four_journal_sha256":list(saved["digests_2"]),
                "base_selection":"All stations receiving observer 13 by version 3, including 13.",
                "base_stations":anchors,"reachable_candidate_owners":len(candidate),
                "matched_terminal_hand_stations_in_base":sorted(booked & set(anchors)),
                "range_panels":panels,"added_stationary_hand":{"owner":relay,"arrival":arrivals[relay],
                    "native_status_across_words":material[:,relay,22].tolist(),
                    "sampler":"Independent Ramsey preparations. One commanded pulse per locally productive version; identical version-dependent law on each source word.",
                    "acquisition":hand}}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--acquire",action="store_true")
    cli.add_argument("--tables",type=Path)
    cli.add_argument("--verify",action="store_true")
    args=cli.parse_args()
    result = run(args.acquire,args.tables)
    if args.verify:
        if json.loads(OUTPUT.read_text()) != result:
            raise ValueError("Level 2 source search or relay hand differs")
        print("Verified four bounded Level 2 ranges and stationary relay hand.")
    else:
        OUTPUT.write_text(json.dumps(result,indent=2)+"\n")
