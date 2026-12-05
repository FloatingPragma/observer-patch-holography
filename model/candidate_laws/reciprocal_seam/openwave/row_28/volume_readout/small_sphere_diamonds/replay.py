"""Compare common small-sphere record intervals with the frozen vacuum volume law."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import subprocess

from model.cosmology import PIXEL_AREA

from ...emitting_beacon.access.causal_growth import (
    all_consultations, credited_parents, read_registered,
)
from ...emitting_beacon.access.observer_reach import ARCHIVE, RELEASE, require, shortest


HERE = Path(__file__).resolve().parent
LEVELS = (1, 2, 3)


def past(parents, end):
    remaining = [end]
    seen = set()
    while remaining:
        event = remaining.pop()
        if event not in seen:
            seen.add(event)
            remaining.extend(parents[event])
    return seen


def diamond(parents, start, end):
    members = {start}
    for x in sorted(past(parents, end), key=lambda y: (y[1], y[0])):
        if members.intersection(parents[x]):
            members.add(x)
    require(end in members, "No recorded path between the two endpoint events")
    return members


def read_ldc(collider, manifest, level, owner, tip, rule, parents):
    result = subprocess.run(
        ["node", "tools/causal-set.mjs", "events", "--level", str(level),
         "--observer", str(owner), "--tip", str(tip), "--scope", "past", "--rule", rule],
        cwd=collider, check=True, capture_output=True,
    )
    data = json.loads(result.stdout)
    source = data["source"]
    require(data["rule"] == rule and data["scope"] == "past"
            and (data["center_offset"], data["tip_version"]) == (owner, tip)
            and source["level"] == level and source["release"] == RELEASE
            and source["native_kernel_sha256"] == manifest["native_kernel_sha256"]
            and int(source["seed"]) == manifest["seed"], "Unexpected Collider input")
    events = list(map(tuple, data["events_owner_offset_and_version"]))
    received = {x: set() for x in events}
    require(len(received) == len(events), "Duplicate event ID")
    for a, b in data["covers_earlier_later_indices"]:
        received[events[b]].add(events[a])
    expected = {x: parents[x] for x in past(parents, (owner, tip))}
    require(received == expected, "Collider and native archive differ on the past record")
    return received


def logcosh(x):
    return x + math.log1p(math.exp(-2*x)) - math.log(2)


def volume_profile(x):
    return 2*logcosh(x/2) - math.tanh(x/2)**2


def integrate_profile(x):
    # Independent midpoint integration of the volume of the round radar
    # slices. The profile derivative in the coordinate u=x/2 is 2 tanh³u.
    dx = x/(2*4096)
    return dx*math.fsum(2*math.tanh((i+0.5)*dx)**3 for i in range(4096))


def forecast():
    match = math.sqrt(math.pi/(5*float(PIXEL_AREA)))
    v = [volume_profile(match*k) for k in (1, 2, 4)]
    independently = [integrate_profile(match*k) for k in (1, 2, 4)]
    require(all(math.isclose(a, b, rel_tol=1e-6) for a, b in zip(v, independently)),
            "Closed form and direct volume integral disagree")
    doubled, held = v[1]/v[0], v[2]/v[0]
    require(13 < doubled < 14 and 124 < held < 125, "Unexpected vacuum references")
    return {"H_times_short_duration": round(match, 10),
            "vacuum_ratios_2T_T_and_4T_T": [round(doubled, 9), round(held, 9)],
            "flat_ratios_2T_T_and_4T_T": [16, 256],
            "shifted_equal_duration_vacuum_ratio": 1,
            "absolute_four_volume_ratio_at_next_level_for_double_duration": 16}


def verify_flat_witnesses(primary, manifest):
    witnesses = json.loads((HERE/"flat-witnesses.json").read_bytes())
    labels = list(map(tuple, witnesses["events_owner_offset_and_version"]))
    require(len(labels) == 15 and set(labels) == diamond(primary, (0, 0), (0, 4))
            and witnesses["source"]["release"] == RELEASE
            and witnesses["source"]["native_kernel_sha256"] == manifest["native_kernel_sha256"]
            and int(witnesses["source"]["seed"]) == manifest["seed"],
            "Flat witness is not the Level 1 shared short interval")
    ancestor = {y: past(primary, y) for y in labels}
    for dim, points in witnesses["charts"].items():
        require(len(points) == len(labels) and all(len(x) == 4 and x[0] == 1000*v
                and all(type(c) is int for c in x) for (_, v), x in zip(labels, points)),
                "Changed exact witness coordinates")
        ordered = 0
        for (x, u), (y, v) in combinations(zip(labels, points), 2):
            dt = v[0]-u[0]
            m = dt*dt - sum((a-b)**2 for a, b in zip(u[1:], v[1:]))
            expected = x in ancestor[y]
            require(y not in ancestor[x] and (dt > 0 and m > 0 if expected else m < 0),
                    "Flat witness does not reproduce the archived comparison")
            ordered += expected
        require(ordered == 60, "Changed ordered-pair count")
        if dim == "2":
            require(all(x[-1] == 0 for x in points), "Planar witness is not planar")
        else:
            p, *others = [x[1:] for x in points if x[0] == 1000]
            a, b, c = [[x-y for x, y in zip(q, p)] for q in others]
            signed = sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))
            require(dim == "3" and signed != 0, "Nonplanar witness does not realize rank three")
    require(set(witnesses["charts"]) == {"2", "3"}, "Both comparison charts required")


def collect(collider, archive, level):
    ports, loads, words, m_sha, j_sha = read_registered(archive, level)
    manifest = json.loads((archive/f"level{level}"/"manifest.json").read_bytes())
    seals, credited = credited_parents(ports, loads, words)
    later = all_consultations(ports, seals)
    distances = shortest(ports, 0)
    ticks = 2**level
    witness = (3, 4*ticks+1)
    apex = (0, 4*ticks)
    require(apex in credited[witness] and apex not in past(credited, (3, 4*ticks)),
            "No independently identified credited receipt of the central latest event")
    primary = read_ldc(collider, manifest, level, 0, apex[1], "credited", credited)
    peer = read_ldc(collider, manifest, level, *witness, "credited", credited)
    consult = read_ldc(collider, manifest, level, 0, apex[1], "consultations", later)
    if level == 1:
        verify_flat_witnesses(primary, manifest)
    windows = [(0, ticks), (0, 2*ticks), (0, 4*ticks), (ticks, 2*ticks), (2*ticks, 3*ticks)]
    rows = []
    for a, b in windows:
        start, end = (0, a), (0, b)
        common = diamond(primary, start, end)
        other = diamond(peer, start, end)
        require(common == other and all(primary[x] == peer[x] for x in common),
                "A named peer reconstructs a different interval or set of dependencies")
        pairs = [(x, sorted(primary[x])) for x in sorted(common)]
        digest = sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()
        count = len(diamond(consult, start, end))
        eligible = {(owner, d) for owner, d in distances.items() if 2*d <= b-a}
        slack = min(seals[owner] - (b-d) for owner, d in eligible)
        shape = sum(b-a+1-2*d for _, d in eligible)
        require(slack >= 0 and shape == count, "The exact uncapped consultation formula did not apply")
        rows.append({"central_endpoints": [start, end], "shared_credited_events_closed": len(common),
                     "shared_credited_events_interior": len(common)-2,
                     "credited_events_and_all_parent_ids_sha256": digest,
                     "central_consultation_events_interior": count-2,
                     "consultation_formula_closed_count": shape,
                     "min_productive_version_slack_for_consultation_formula": slack})
    for key in ("shared_credited_events_interior", "central_consultation_events_interior"):
        a, b, c, _, _ = (row[key] for row in rows)
        require(a > 0 and 0 < Fraction(b, a) < 13 and 0 < Fraction(c, a) < 124,
                "The claimed count proxy rejection no longer follows")
    require(len({rows[i]["shared_credited_events_interior"] for i in (0, 3, 4)}) > 1,
            "The shifted interval no longer distinguishes the count from the reference")
    return {"level": level, "seed": manifest["seed"], "native_kernel_sha256": manifest["native_kernel_sha256"],
            "electric_kernel_sha256": manifest["electric_kernel_sha256"],
            "manifest_sha256": m_sha, "native_archive_journal_sha256": j_sha,
            "central_last_productive_version": seals[0], "other_reader_direct_receipt": witness,
            "windows": rows}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--collider", type=Path, default=Path("../large-defect-collider"))
    p.add_argument("--archive", type=Path, default=ARCHIVE)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    report = {"release": RELEASE, "freeze": "No fitted rates or event density",
              "reference_scope": "Round 3+1 de Sitter vacuum on a geodesic, one proper Planck time per central home tick",
              "reading_scope": "Complete primary settlement and sharp report journals, not an electric or proper-volume measurement",
              "forecast": forecast(), "levels": [collect(args.collider, args.archive, level) for level in LEVELS]}
    output = json.dumps(report, indent=2) + "\n"
    if args.verify:
        require((HERE/"diamonds.json").read_text() == output, "Changed small-sphere diamond receipt")
        print("Verified shared native diamonds and the fit-free volume proxy controls")
    else:
        print(output, end="")


if __name__ == "__main__":
    main()
