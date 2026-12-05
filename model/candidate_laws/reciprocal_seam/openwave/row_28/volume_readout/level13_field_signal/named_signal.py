"""Compare the Level 13 named seam signal with a held local report."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .....electric import CHARGE_THIRDS, ElectricField, swap_term
from ..level13_hands import ARCHIVE, BEACON, CAP, CENTRE, GAPS, SHOTS, calibrate, hand_chip, interval, outward


HERE = Path(__file__).resolve().parent
SEED = 2026120537
HOLD = 2
SECOND = 4


def require(ok, why):
    if not ok:
        raise ValueError(why)


def edge(a, b):
    return min(a, b), max(a, b)


def sides(face):
    return list(pairwise((*face, face[0])))


def compare_inputs():
    names = [HERE/"aperture.json", HERE.parent/"level13_echo/native-echo.json"]
    raw = [p.read_bytes() for p in names]
    chart, book = (json.loads(b) for b in raw)
    require(chart["source"]["level13_manifest_sha256"] == book["manifest_sha256"] == ARCHIVE
            and chart["release"] == book["release"],
            "Inputs do not come from the same electric release")
    pair = [CENTRE, BEACON]
    require(chart["selected_seam"] == pair and book["center"] == CENTRE and
            book["beacon"] == BEACON, "Wrong pair of observers")
    return chart, book, {p.name: sha256(b).hexdigest() for p, b in zip(names, raw)}


def enroll(chart):
    faces = list(map(tuple, chart["faces"]))
    edges = list(map(tuple, chart["edges"]))
    require(len(edges) == len(set(edges)) and all(a < b for a, b in edges),
            "Duplicate or misoriented seams")
    raw = chart["signed_archive_by_edge"]
    require(len(edges) == len(raw) and all(a != -128 and a == -b for a, b in raw),
            "Unknown or unpaired archived signed record")
    face_edges = [{edge(a, b) for a, b in sides(f)} for f in faces]
    require(set(edges) == set.union(*face_edges), "Face and edge audits do not match")
    ij = edges.index((CENTRE, BEACON))
    require([i for i, es in enumerate(face_edges) if edges[ij] in es] == [0],
            "Named edge now has a different field chart")

    # Choose a separated transmitter using only enrolled incidence. It does
    # not operate at either endpoint of the receiving seam.
    adj = [{j for j, other in enumerate(face_edges) if i != j and es & other}
           for i, es in enumerate(face_edges)]
    d = {0: 0}
    q = deque([0])
    while q:
        s = q.popleft()
        for i in sorted(adj[s] - d.keys()):
            d[i] = d[s] + 1
            q.append(i)
    possible = [i for i in d if CENTRE not in faces[i] and BEACON not in faces[i]]
    require(len(d) == len(faces) and possible, "Need a transmitter off the receiving seam")
    sender = min(possible, key=lambda i: (-d[i], faces[i]))
    inc = [[int((a,b) in sides(f)) - int((b,a) in sides(f)) for f in faces] for a,b in edges]
    return faces, edges, sender, d[sender], inc, ij


def prepare(faces, edges, sender):
    """Separate charge-balanced replica on the authenticated wiring."""
    path = faces[sender]
    home = path[0]
    stations = {n for e in edges for n in e}
    graph = {a: {b if u == a else u for u, b in edges if a in (u,b)} for a in stations}
    references = sorted(stations - set(path))[:3]
    require(len(references) == 3, "Need three compensating charges off the loop")
    stocks = dict.fromkeys(stations, 4)
    stocks[home] = 5
    for r in references:
        stocks[r] = 1
    returning = {home:(home,)}
    q = deque([home])
    while q:
        a = q.popleft()
        for b in sorted(graph[a] - returning.keys()):
            returning[b] = (b, *returning[a])
            q.append(b)
    flux = Counter()
    for ref in references:
        for a, b in pairwise(returning[ref]):
            flux[edge(a,b)] += 1 if a < b else -1
    return ElectricField(edges, flux, faces=faces), stocks, references


def wind(field, stocks, path, sense):
    work = stocks.copy()
    route = path if sense == 1 else (path[0], *reversed(path[1:]))
    for a, b in sides(route):
        t = swap_term(work[a], work[b], field.read(a,b))
        work[a], work[b] = t.left, t.right
        field.apply_term(a,b,t)
    require(work == stocks, "Winding left an active source on the route")


def native(faces, edges, sender, launch_word, free=True):
    f, stocks, refs = prepare(faces, edges, sender)
    charge = {a: CHARGE_THIRDS[x] for a, x in stocks.items()}
    traces = []
    for n in range(CAP+1):
        if n in launch_word:
            wind(f, stocks, faces[sender], launch_word[n])
        require(dict(f.divergence()) == charge, "A launch or free kick changed charge")
        signed = [f.read(a,b) for a,b in edges]
        require(all(v == -f.read(b,a) for (a,b),v in zip(edges, signed)), "Lost reciprocal reads")
        traces.append(signed)
        if free:
            f.step(Q(1,3))
    return traces, refs


def difference(a, b):
    return [[x-y for x,y in zip(u,v,strict=True)] for u,v in zip(a,b,strict=True)]


def independent_impulse(inc, sender):
    """Exact seam-only reduction, eliminating the face register."""
    def apply(xs):
        cf = [sum(row[j]*x for row,x in zip(inc,xs)) for j in range(len(inc[0]))]
        return [sum(c*x for c,x in zip(row,cf)) for row in inc]
    current = [3*row[sender] for row in inc]
    prev = [0]*len(inc)
    for i in range(CAP+1):
        yield [Q(x,9**i) for x in current]
        coupling = apply(current)
        if i == 0:
            prev,current = current,[9*x-y for x,y in zip(current,coupling)]
        else:
            prev,current = current,[18*x-y-81*z for x,y,z in zip(current,coupling,prev)]


def local_hands(event):
    # Fresh spectra for both receivers, separate phase origins. Exposures
    # are booked on *field* samples, never inferred from the old Book.
    h, preps = hand_chip()
    rng = np.random.default_rng(SEED)
    eps = sqrt(log(2*2*(CAP+1)*4/.01)/(2*SHOTS))
    data = {}
    for owner, phase_origin in ((CENTRE, .13), (BEACON, .31)):
        counts = []
        for n in range(CAP+1):
            u = expm(-1j * (phase_origin+.17*n)*h)
            probs = [np.abs((u@v)[0])**2 for v in preps]
            counts.append(rng.binomial(SHOTS, probs))
        counts = np.array(counts)
        measured, err = calibrate(counts, eps)
        data[str(owner)] = {"spectral_port_counts": counts.tolist(),
                            "elapsed_to_raw_mark": outward(interval((measured, err), 0, event)),
                            "held_report_minus_raw_mark": outward(interval((measured, err), event, event+HOLD))}
        lo, hi = data[str(owner)]["held_report_minus_raw_mark"]
        require(0 < lo < .34 < hi, "Hand does not resolve the booked reporting delay")
    return data


def publish(readings, hold):
    """One identified signed detector event retained until its local release."""
    pending = seen = None
    journal = []
    for i, v in enumerate(readings):
        if seen is None and v:
            seen = i, v
            pending = seen
        if pending is not None and i == pending[0] + hold:
            journal.append((pending[0], i, pending[1]))
            pending = None
    require(pending is None, "Reporting window censored the held mark")
    return journal


def report():
    chart, book, provenance = compare_inputs()
    faces, edges, source_idx, distance, C, ij = enroll(chart)
    blank, refs = native(faces, edges, source_idx, {})
    plus, _ = native(faces, edges, source_idx, {0:1})
    minus, _ = native(faces, edges, source_idx, {0:-1})
    late, _ = native(faces, edges, source_idx, {SECOND:1})
    both, _ = native(faces, edges, source_idx, {0:1, SECOND:-1})
    quiet, _ = native(faces, edges, source_idx, {0:1}, free=False)
    quiet_blank, _ = native(faces, edges, source_idx, {}, free=False)
    direct = difference(plus, blank)
    neg = difference(minus, blank)
    held = difference(late, blank)
    zeros = [[Q(0)]*len(edges) for _ in range(SECOND)]
    require(direct == list(independent_impulse(C, source_idx)), "Two implementations differ")
    require(neg == [[-x for x in a] for a in direct], "Opposite winding did not flip every read")
    require(held == zeros+direct[:-SECOND], "Held pulse not a translated copy")
    require(difference(both,blank) == difference(direct,held), "Wrong two-mark superposition")
    require(not any(a[ij] for a in difference(quiet,quiet_blank)), "Receiving seam moved without a kick")
    samples = [a[ij] for a in direct]
    event = next(i for i,v in enumerate(samples) if v)
    require(event == distance and event > 0 and event+HOLD+SECOND <= CAP,
            "No isolated front at the named seam")
    # A deliberately delayed publication affects only the retained time
    # label, not the continuously sampled electric response.
    prompt_report = publish(samples, 0)
    held_report = publish(samples, HOLD)
    require(prompt_report == [(event,event,samples[event])] and
            held_report == [(event,event+HOLD,samples[event])] and not publish([0]*len(samples), HOLD),
            "Reporting gate changed the read or created a spurious identity")
    wall = local_hands(event)
    return {
        "manifest_sha256": ARCHIVE, "release": book["release"], "provenance_sha256": provenance,
        "scope": "New source/wave/clock simulation on enrolled geometry. Not archive-native clock or light data.",
        "independently_checked_signed_samples": len(edges) * len(direct),
        "receiver_pair": [CENTRE, BEACON], "transmitter_face": list(faces[source_idx]),
        "parked_compensators": refs, "face_hops_from_transmitter_to_receiving_face": distance,
        "raw_first_mark": {"detector_id": f"field:{CENTRE}:{BEACON}:positive:early",
                           "sample": event, "outward_values_by_endpoint": [str(samples[event]), str(-samples[event])]},
        "raw_held_launch_mark": {"detector_id": f"field:{CENTRE}:{BEACON}:positive:held",
                                 "sample": event+SECOND, "held_launch_offset": SECOND,
                                 "exact_signed_records_repeated_by_endpoint": CAP+1-SECOND},
        "delayed_publication": {"read_event": event, "published_event": event+HOLD,
                                "raw_read_unchanged": True, "raw_signed_value":str(held_report[0][2]),
                                "units": "field samples"},
        "book_wait_control_distinct_clock": {str(a["wait_beacon_versions"]): a["center_reply_version"]
                                               for a in book["echoes"]},
        "source_reference_and_signed_receiver_words": {
            "blank": [str(a[ij]) for a in blank], "positive": [str(x) for x in samples],
            "reversed": [str(a[ij]) for a in neg], "held_launch": [str(a[ij]) for a in held]},
        "commissioned_field_clock_counts": {"seed": SEED, "sample_indices": list(range(CAP+1)),
                                              "shots": SHOTS, "spectral_gaps": GAPS, "hands": wall},
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    out = json.dumps(report(), indent=2)+"\n"
    if args.verify:
        require(out == (HERE/"named-signal.json").read_text(), "Changed field signal receipt")
        print("Verified both ends of the Level 13 signed field and service controls")
    else:
        print(out, end="")


if __name__ == "__main__":
    main()
