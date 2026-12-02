"""Time tagged two- and three-reflector paths on productive observer-record dependencies."""
import argparse
from collections import Counter, defaultdict, deque
from functools import cache
from itertools import combinations
import json
from math import asinh, pi, sinh, sqrt, tanh
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from model.candidate_laws.reciprocal_seam.openwave.row_30.cross_level import (
    RUNS, central_reads, check_digest, enrolled_graph, level202_rows,
)
from model.candidate_laws.reciprocal_seam.v3.clocks.audit import GAP, UNIT, pulse_probabilities

HERE = Path(__file__).resolve().parent
STOP = 16


def transverse_control():
    """Read equal-radius radial and transverse optical times from an independent known geometry."""
    radius = 2.5
    # Four stationary directions at mutual angle arccos(-1/3). Compare triangular
    # itineraries independently on each shell. Unit central proper-time speed is one.
    def closed_time(s, R):
        return 2*s + 2*R*asinh(sqrt(2/3)*sinh(s/R))
    durations = [2,4,8]
    wanted = [closed_time(T/2,radius) for T in durations]
    recovered = brentq(lambda R: closed_time(1,R)-wanted[0],0.1,100)
    rest = [closed_time(T/2,recovered) for T in durations[1:]]
    require(abs(radius-recovered)<1e-8 and np.allclose(rest,wanted[1:]),"Static range control failed")
    flat = [T*(1+sqrt(2/3)) for T in durations]
    return {"comparison":"Known static de Sitter optical geometry with four tetrahedral directions. No v3 sample.",
            "supplied_radius":radius,"radius_from_first_radial_and_transverse_clock":round(recovered,8),
            "direct_return_times":durations,"three_leg_return_times":[round(t,8) for t in wanted],
            "predicted_three_leg_times_at_other_durations":[round(t,8) for t in rest],
            "flat_space_three_leg_return_times":[round(t,8) for t in flat],
            "proper_waist_areas_on_control":[round(4*pi*(radius*tanh(T/(2*radius)))**2,8) for T in durations]}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def clock_panel(stop, level):
    """Sample a fresh transverse clock hand per comparison. Blindly unwrap its measured phase."""
    copies = 65536
    rng = np.random.default_rng(202612020 + level)
    pulses = np.arange(stop+1)
    clicks = rng.binomial(copies, pulse_probabilities(pulses, GAP))
    quadratures = clicks / copies - 1/6
    angles = np.unwrap(np.arctan2(quadratures[:,1], quadratures[:,0]))
    ticks = (angles - angles[0]) / (UNIT * GAP)
    require(np.all(np.rint(ticks) == pulses), "Readout cannot resolve the declared pulse sequence")
    return {"preparations_per_axis": copies, "click_counts_by_version": clicks.tolist(),
            "nominal_gap_per_native_exposure": GAP,
            "measured_pulse_equivalents": np.round(ticks, 5).tolist(),
            "maximum_absolute_pulse_error": round(float(np.max(np.abs(ticks-pulses))),5)}


def run(level, center, address_base, row, archive_words, named_journal, provenance):
    enrolled = enrolled_graph(row)

    @cache
    def recorded(owner):
        # Reconstruct each reporting owner's ties in native slot order. The first
        # ingress of a newly read source is that of its earliest enrolled supplier.
        seen = {owner:(0,3,int(row(owner)[1][0]))}
        front = {o:slot for slot,o in sorted(enrolled(owner).items())}
        suppliers = {}
        for v in range(1,STOP+1):
            if not front:
                break
            suppliers[v] = tuple(enrolled(owner)[s] for s in sorted(set(front.values())))
            for o,slot in front.items():
                seen[o] = (v,slot,int(row(o)[1][0]))
            nxt = {}
            if v < STOP:
                for o,slot in sorted(front.items(),key=lambda it: it[1]):
                    for peer in enrolled(o).values():
                        if peer not in seen:
                            nxt.setdefault(peer,slot)
            front = nxt
        if archive_words is not None:
            native = archive_words[owner]
            selection = np.flatnonzero((native != 65535) & ((native >> 4) <= STOP))
            wanted = {int(o):(int(native[o]>>4), int(native[o]&3), int((native[o]>>2)&3))
                      for o in selection}
            require(seen == wanted,"Replicated origin, value, version or ingress differs")
        if owner == center and named_journal is not None:
            require(seen == named_journal, "Central journal differs from literal local replay")
        return seen,suppliers

    center_reads, center_parents = recorded(center)
    limit = min(STOP, max(center_parents, default=0))
    # A successful acknowledgment by the stop event is inside its causal past.
    tip = (center,limit)
    seen, queue, successors = {tip}, [tip], defaultdict(list)
    while queue:
        node = queue.pop()
        owner,v = node
        if not v:
            continue
        records, suppliers = recorded(owner)
        require(v in suppliers,"Missing productive update")
        for peer in suppliers[v]:
            # Confirm each first receipt has the same payload at the cited
            # supplier on its preceding version, independently of mailbox ancestry.
            backlogs = recorded(peer)[0]
            slot = next(s for s,o in enrolled(owner).items() if o == peer)
            for tag,(n,port,q) in records.items():
                if n == v and port == slot:
                    require(backlogs[tag][0] == v-1 and backlogs[tag][2] == q,
                            "Supplier did not observe the acknowledged input")
        for source in (owner,*suppliers[v]):
            parent = (source,v-1)
            successors[parent].append(node)
            if parent not in seen:
                seen.add(parent)
                queue.append(parent)

    @cache
    def send(owner, version):
        # Separate tagged challenge or reply. Forward only at a recorded read of
        # a preceding public snapshot, including the producer's own carry-forward.
        pending = deque([(owner,version)])
        reached = {pending[0]}
        first = {owner:version}
        while pending:
            for node in successors[pending.popleft()]:
                if node in reached:
                    continue
                reached.add(node)
                pending.append(node)
                first.setdefault(node[0],node[1])
        return first

    outward = send(center,0)
    reflected = defaultdict(list)
    for o,t in outward.items():
        if o == center:
            continue
        result = send(o,t).get(center)
        if result is not None:
            reflected[result].append(o)
    def closed(i,j):
        at_j = send(i, outward[i]).get(j)
        return send(j,at_j).get(center) if at_j is not None else None

    shells = {}
    for duration in (2,4,8):
        reflectors = sorted(reflected[duration])
        counts = Counter()
        witnesses = {}
        diameters = defaultdict(set)
        valid_dist = {}
        def sample(kind, ids, clocks):
            if kind not in witnesses:
                witnesses[kind] = {"station_addresses":[str(address_base+x) for x in ids],
                                   "central_clock_pulses":clocks}
        for i,j in combinations(reflectors,2):
            ij,ji = closed(i,j),closed(j,i)
            if ij is None or ji is None:
                counts["censored"] += 1
                continue
            counts["two_orders_observed"] += 1
            if ij != ji:
                counts["order_asymmetry"] += 1
                sample("order_asymmetry",[i,j],[duration,ij,ji])
            if max(ij,ji)>2*duration or min(ij,ji)<duration:
                counts["outside_radial_triangle_bound"] += 1
                sample("outside_radial_triangle_bound",[i,j],[duration,ij,ji])
            if ij == ji and duration < ij <= 2*duration:
                valid_dist[i,j] = ij-duration
                if ij == 2*duration:
                    diameters[i].add(j)
                    diameters[j].add(i)
        for i, antipodes in diameters.items():
            for j,k in combinations(sorted(antipodes),2):
                if valid_dist.get(tuple(sorted((j,k))),0) > 0:
                    counts["two_distinct_measured_antipodes"] += 1
                    sample("two_distinct_measured_antipodes",[i,j,k],
                           [duration, 2*duration, 2*duration, duration+valid_dist[tuple(sorted((j,k)))]])
        shells[str(duration)] = {"reflectors":len(reflectors),"pairs":len(reflectors)*(len(reflectors)-1)//2,
                                "counts":dict(sorted(counts.items())),"witnesses":witnesses}
    return {"level":level, "center":str(center+address_base),"last_tested_version":limit,
            "center_original_reports_through_tested_version":len(center_reads),"checked_owner_histories":recorded.cache_info().currsize,
            "original_events_in_final_tip_past":len(seen), "input_digest":provenance,
            "reply_duration_histogram":{str(k):len(v) for k,v in sorted(reflected.items())},
            "same_duration_challenges":shells, "added_local_clock_readout":clock_panel(limit,level)}


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material",type=Path)
    cli.add_argument("--verify",action="store_true")
    args=cli.parse_args()
    small=[]
    for item in json.loads((RUNS/"manifest.json").read_text())["runs"]:
        p=RUNS/item["archive"]
        check_digest(p,item["archive_sha256"])
        with np.load(p) as a:
            graph,rows,words=a["neighbors"],a["primary_rows"],a["first_receipts"]
        def row(o):
            return tuple(map(int,graph[o])),rows[o]
        small.append(run(item["level"],0,0,row,words,None,item["archive_sha256"]))
    directory=RUNS/"level202-r3000"
    report=json.loads((directory/"level202-central.json").read_text())
    reader=level202_rows(args.material,report)
    base=int(report["key_offset_base"])
    home=int(report["observer_native_address"])-base
    cap=central_reads(directory/report["journal"],report,max_version=STOP)
    large=run(202,home,base,lambda o: reader(np.uint64(o)),None,cap,report["journal_file_sha256"])
    result={"source":"Reciprocal Seam v3, original productive first-receipt dependencies.",
            "instrument":"Fresh causal tags attached to actual snapshot comparisons, immediate acknowledgment at designated stations and one hand pulse per productive central commit. No tag produces or delays an underlying commit.",
            "durations_in_central_pulses":[2,4,8],"small_complete_spheres":small,"level202_certified_window":large,
            "transverse_positive_control":transverse_control()}
    if args.verify:
        require(result==json.loads((HERE/"results.json").read_text()),"Replay differs from receipt")
    else:
        print(json.dumps(result,indent=2))


if __name__ == "__main__":
    main()
