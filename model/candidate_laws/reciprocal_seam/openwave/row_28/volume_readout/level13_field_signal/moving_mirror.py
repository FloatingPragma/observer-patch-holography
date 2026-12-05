"""Test whether booked motion of a native stock changes a signed Level 13 pilot."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

from .....electric import CHARGE_THIRDS, ElectricField, swap_term
from .....cosmology.level13_observers.history.stream import ARCHIVE, EXPECTED, RELEASE, require


HERE = Path(__file__).resolve().parent
OUT = HERE/"moving-mirror.json"
A, B = 0, 67108864
LAST = 8
FORMATS = {
    "neighbors.u32": Struct("<3I"), "reverse.u8": Struct("<3B"),
    "electric.i8": Struct("<8b"), "rows.u8": Struct("<48B"),
}


def edge(a, b):
    return (min(a, b), max(a, b))


def sides(face):
    return tuple(zip(face, face[1:] + face[:1]))


def mounted(archive):
    root = archive/"level13"
    raw = (root/"manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == EXPECTED["level13"], "Wrong Level 13 archive")
    m = json.loads(raw)
    require(m["release"] == RELEASE and m["run"] == "level13", "Wrong electric release")
    records = {}

    @cache
    def read(a, name):
        fmt = FORMATS[name]
        path = root/"material"/name
        require(path.stat().st_size == m["files"][f"level13/material/{name}"]["bytes"],
                "Unexpected material extent")
        with path.open("rb") as f:
            f.seek(a*fmt.size)
            record = f.read(fmt.size)
        records[name, a] = record
        return fmt.unpack(record)

    def on_link(a, s):
        b, t = read(a, "neighbors.u32")[s], read(a, "reverse.u8")[s]
        require(read(b, "neighbors.u32")[t] == a and read(b, "reverse.u8")[t] == s,
                "Nonreciprocal native seam")
        open_a = (read(a, "rows.u8")[7] >> s) & 1
        open_b = (read(b, "rows.u8")[7] >> t) & 1
        x, y = read(a, "electric.i8")[s], read(b, "electric.i8")[t]
        if open_a and open_b:
            require(x != -128 and y != -128 and x == -y, "Peer signs do not agree")
        return b, t, bool(open_a and open_b), x, y

    def cycle(a, s):
        start = a, s
        trace = []
        while len(trace) < 6:
            b, t, enrolled, x, y = on_link(a, s)
            trace.append({"owner": a, "slot": s, "peer": b, "peer_slot": t,
                          "enrolled": enrolled, "primary_flux_changes_at_both_ends": [x, y]})
            a, s = b, (t+1) % 3
            if (a, s) == start:
                require(len({v["owner"] for v in trace}) == len(trace), "Face repeats owner")
                return trace
        raise ValueError("Did not close a native face near observer 0")

    end_a = read(A, "neighbors.u32").index(B)
    end_b = read(B, "neighbors.u32").index(A)
    tours = [cycle(A, end_a), cycle(B, end_b)]
    active = [route for route in tours if all(v["enrolled"] for v in route)]
    require(len(active) == 1 and len(active[0]) == 5, "Different open face")
    ring = tuple(v["owner"] for v in active[0])
    require(edge(A, B) in {edge(*e) for e in sides(ring)}, "Stock edge absent from free face")
    owners = sorted({a for _, a in records})
    digest = sha256()
    for (name, a), word in sorted(records.items()):
        digest.update(name.encode()+b"\x00"+a.to_bytes(8, "little")+word)
    return ring, {"release": RELEASE, "manifest_sha256": EXPECTED["level13"],
                  "row_span_count": dict(sorted(Counter(name for name, _ in records).items())),
                  "sampled_owners": owners, "sample_sha256": digest.hexdigest(),
                  "both_named_seam_incident_face_tours": tours}


def prepare(ring, marker, signed_winding):
    # A constructed, Gauss-balanced preparation on the mounted wiring.
    # Match the stock words within all three pilot arms. Unit circulation
    # has no divergence and is separate from the stock's balanced field.
    initial = Counter()
    stocks = dict.fromkeys(ring, 0)
    stocks[A] = {"charged": 5, "neutral": 4}[marker]
    if marker == "charged":
        i = ring.index(A)
        path = ring[i:] + ring[:i]
        for n, ref in enumerate(path[1:], 1):
            if ref == B:
                continue
            stocks[ref] = 1
            for a, b in zip(reversed(path[1:n+1]), reversed(path[:n])):
                initial[edge(a, b)] += 1 if a < b else -1
    for a, b in sides(ring):
        initial[edge(a, b)] += signed_winding * (1 if a < b else -1)
    return stocks, initial


def run(ring, marker, winding, appointment_pair, *, opening=True):
    wires = tuple(sorted(edge(a,b) for a,b in sides(ring)))
    stocks, initial = prepare(ring, marker, winding)
    original = stocks.copy()
    field = ElectricField(wires, initial, faces=(ring,) if opening else ())
    motion = {} if not appointment_pair else dict(zip(appointment_pair, ((A, B), (B, A))))
    words = []
    trajectory = []
    for t in range(LAST+1):
        if t in motion:
            a, b = motion[t]
            require(stocks[a] == original[A] and stocks[b] == 0, "Motion did not carry the marked stock")
            term = swap_term(stocks[a], stocks[b], field.read(a, b))
            field.apply_term(a, b, term)
            stocks[a], stocks[b] = term.left, term.right
        if t:
            field.step(Q(1, 3))
        require(field.divergence() == {a: CHARGE_THIRDS[s] for a, s in stocks.items()},
                "A closed electric read changed the calibrated owner charge")
        require(all(field.read(a,b) == -field.read(b,a) for a,b in wires), "Peer reads disagree")
        words.append(tuple(field.read(a, b) for a, b in wires)
                     + (sum(field.read(a,b) for a,b in sides(ring)),
                        field._magnetic[ring] if opening else 0))
        trajectory.append(next(a for a, s in stocks.items() if s == original[A]))
    require(stocks == original, "Control did not return the marker")
    return tuple(words), trajectory, wires.index((A, B))


def linear_contrast(on, blank):
    return tuple(tuple(a-b for a,b in zip(x,y)) for x,y in zip(on,blank))


def readouts(ring):
    words = ("parked", "move_and_return", "held_later_move_and_return")
    plans = ((), (1, 4), (2, 6))
    results = {}
    for marker in ("charged", "neutral"):
        basic = None
        witness = None
        trace = {}
        for word, plan in zip(words, plans):
            blank, itinerary, seam = run(ring, marker, 0, plan)
            pos, i1, _ = run(ring, marker, 1, plan)
            neg, i2, _ = run(ring, marker, -1, plan)
            require(itinerary == i1 == i2, "Pulse arms disagree on stock records")
            pos_shift, neg_shift = linear_contrast(pos, blank), linear_contrast(neg, blank)
            require(all(x == -y for a,b in zip(pos_shift, neg_shift) for x,y in zip(a,b)),
                    "Signed pilot reversal differs")
            if basic is None:
                basic = (blank, pos, neg, pos_shift)
            require(pos_shift == basic[3], "Reflection changed a signed field comparison")
            if plan:
                require(itinerary != trace["parked"]["marker_owner_at_each_booked_read"],
                        "Motion arm did not give distinct observer records")
                # An uncalibrated intensity-only baseline subtraction can
                # change even though the signed pilot does not. A symmetric
                # signed launch removes that cross term without assuming b=0.
                for t, (m0,m1,m2,s0,s1,s2) in enumerate(zip(blank,pos,neg,*basic[:3])):
                    mo = m1[seam]**2-m0[seam]**2
                    st = s1[seam]**2-s0[seam]**2
                    mv_even = (m1[seam]**2+m2[seam]**2-2*m0[seam]**2)/2
                    st_even = (s1[seam]**2+s2[seam]**2-2*s0[seam]**2)/2
                    require(mv_even == st_even == pos_shift[t][seam]**2,
                            "Even-power pilot did not remove background interference")
                    if witness is None and mo != st:
                        witness = {"arm": word, "read": t,
                                   "parked_raw_signed_blank_plus_minus": [str(q[seam]) for q in (s0,s1,s2)],
                                   "moved_raw_signed_blank_plus_minus": [str(q[seam]) for q in (m0,m1,m2)],
                                   "parked_plus_intensity_minus_blank": str(st),
                                   "moved_plus_intensity_minus_blank": str(mo),
                                   "common_symmetric_intensity_contrast": str(mv_even)}
            trace[word] = {"booked_motion_events": list(plan),
                           "marker_owner_at_each_booked_read": itinerary,
                           "named_seam_signed_pilot": [str(frame[seam]) for frame in pos_shift],
                           "named_seam_raw_blank_plus_minus": [[str(arm[t][seam]) for arm in (blank, pos, neg)]
                                                                 for t in range(len(blank))]}
        shut_1, _, _ = run(ring, marker, 1, plans[0], opening=False)
        shut_0, _, _ = run(ring, marker, 0, plans[0], opening=False)
        require(linear_contrast(shut_1, shut_0)[1][seam] != basic[3][1][seam],
                "Changed circuit could not be distinguished by the named receiver")
        results[marker] = {
            "matched_open_face_controls": trace,
            "signed_mixed_difference_nonzero_count": 0,
            "signed_mixed_difference_entries_checked": (len(plans)-1)*(LAST+1)*(len(ring)+2)*2,
            "positive_changed_booking_control_at_read_one": {
                "normal_active_face_signed_pilot": str(basic[3][1][seam]),
                "omit_face_from_outset_signed_pilot": str(linear_contrast(shut_1, shut_0)[1][seam])},
            "single_signed_intensity_false_positive": witness,
        }
    require(results["charged"]["single_signed_intensity_false_positive"] is not None,
            "No witnessed intensity confound")
    return results


def emitter_control():
    # Exact reference for a stable independently emitting source in a
    # homogeneous constant-H model, not a native clock/emitter qualification.
    growth, z0, inv_source = Q(11,10), Q(1,10), Q(2,3)
    inverse = [inv_source * (1 + z0 * growth**i) for i in range(4)]
    d0, d1 = inverse[1]-inverse[0], inverse[2]-inverse[1]
    inferred = d1/d0
    held = inverse[2]+inferred*d1
    require(inferred == growth and held == inverse[3], "Held inverse frequency missed")
    # A freely specified emitted carrier can duplicate these captures at the
    # same receiving times on a fixed flight path without any expansion.
    counterfeit_emitted = inverse
    return {"four_reference_inverse_frequencies": [str(x) for x in inverse],
            "inferred_exp_H_delta_tau_from_first_three": str(inferred),
            "held_fourth_inverse_frequency": str(held),
            "flat_fixed_delay_counterfeit_inverse_emitted_frequencies": [str(x) for x in counterfeit_emitted]}


def report(archive):
    ring, source = mounted(archive)
    return {"aperture": source, "named_analyzer_outward": [A,B],
            "checked_face": list(ring), "read_ordinals_not_proper_time": list(range(LAST+1)),
            "arms": readouts(ring), "stable_emitter_analytic_control": emitter_control()}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    args = cli.parse_args()
    actual = json.dumps(report(args.archive), indent=2) + "\n"
    if args.verify:
        require(OUT.read_text() == actual, "Moving-stock reflector receipt differs")
        print("Verified both stock trajectories, signed pilot and source-chirp control")
    else:
        print(actual, end="")


if __name__ == "__main__":
    main()
