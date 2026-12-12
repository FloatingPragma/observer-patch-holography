"""Closed angular transport, reciprocal impulses and calibrated flight counts."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import exp
from pathlib import Path

from ...row_26.vacuum_release.sphere import Survey, SEED
from ...row_26.vacuum_release.cone.measure import factor
from ...row_26.vacuum_release.boundary import images, KAPPA, G
from .detector import (
    Detector,
    trial,
    match,
    hands,
    MAX_BANKS,
    SEED_HAND,
    THRESHOLD,
    UNIT,
)
from .atlas import charts, first, require, rim

HERE = Path(__file__).resolve().parent


def straight(s, pole, a, b, det):
    stamps = det.echo(a, b)
    for x, y, i in ((a, b, 0), (b, a, 2)):
        z = first(s, pole, x, y)
        require(sum(z["paths"]) == 1 and z["first"] == 4, "Non-unique side")
        match(z, stamps[i], 0 if not i else stamps[1]["at"])
    hand = det.hand(a, b, 0, stamps[-1]["at"])
    return dict(endpoints=[a, b], front=stamps[0], reverse=stamps[2], hand=hand)


def polygon(s, pole, ring, det):
    landmarks = ring[4][::4]
    chords = [
        straight(s, pole, a, b, det)
        for a, b in zip(landmarks, landmarks[1:] + landmarks[:1], strict=True)
    ]
    radii = [straight(s, pole, pole, b, det) for b in landmarks]
    turns = []

    def index(shot):
        values = shot["sides"]
        require(
            len(values) == 6 and sum(w > THRESHOLD for w in values) == 1,
            "Ambiguous arrival sector",
        )
        return values.index(max(values))

    for j, station in enumerate(landmarks):
        x = index(chords[j - 1]["front"])
        y = index(chords[j]["reverse"])
        z = index(radii[j]["front"])
        rot = (y - x - 3) % 6
        require(
            rot in (1, 5) and (x + y - 2 * z) % 6 == 0,
            "Radial or neighboring markers disagree",
        )
        turns.append(
            dict(
                station=station,
                previous=x,
                centre=z,
                following=y,
                step=1 if rot == 1 else -1,
            )
        )
    require(len({q["step"] for q in turns}) == 1, "Nonuniform transport")
    return dict(
        chords=chords,
        radii=radii,
        turns=turns,
        missing_sectors=6 - abs(sum(z["step"] for z in turns)),
    )


def radial(s, pole, sender, det):
    marks = det.echo(pole, sender)
    z = first(s, pole, pole, sender)
    y = first(s, pole, sender, pole)
    match(z, marks[0], 0)
    match(y, marks[2], marks[1]["at"])
    ratio = Q(y["magnetic"]) / Q(z["magnetic"])
    f, g = marks[0]["delta"], marks[2]["delta"]
    low, high = Q(g - 1, f + 1), Q(g + 1, f - 1)
    require(low <= ratio <= high, "Reciprocity")
    return dict(
        sender=sender,
        reciprocal_ratio=str(ratio),
        counter_bounds=[str(low), str(high)],
        marks=marks,
        home=det.hand(pole, sender, 0, marks[-1]["at"]),
    )


def panel(s, det, ring):
    pole = ring[0][0]
    poly = polygon(s, pole, ring, det)
    pulse = radial(s, pole, ring[4][2], det)
    p = Q(6, 6 - poly["missing_sectors"])
    require(
        p == Q(pulse["reciprocal_ratio"]), "Angular and transfer estimates disagree"
    )
    rows = []
    for r in (2, 4):
        start = r // 2
        for off in range(-r // 2, r // 2 + 1):
            i = start + len(ring[r]) // 2 + off
            a, b = ring[r][start], ring[r][i]
            h = trial(det, pole, a, b)
            rows.append(
                dict(depth=r, offset=off, short_arc=len(ring[r]) // 2 - abs(off), **h)
            )
    return dict(
        centre=pole,
        ring_two=ring[2],
        ring_four=ring[4],
        polygon=poly,
        radial=pulse,
        p=str(p),
        trials=rows,
    )


def receipt(s):
    # Same archive and same whole enrollment as the matter calculation.
    root = HERE.parents[2]
    raw = (root / "runs/manifest.json").read_bytes()
    digest = sha256(raw).hexdigest()
    manifest = json.loads(raw)
    reg = next(x for x in manifest["runs"] if x["level"] == 4 and x["seed"] == SEED)
    require(
        digest == "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
        and manifest["release"] == "20261203-electric-seams-v1",
        "Unregistered archive",
    )
    book = json.loads(
        (HERE.parents[1] / "row_26/vacuum_release/cone/measurements.json").read_text()
    )
    sphere = next(a for a in book["spheres"] if a["level"] == 4)
    require(
        sphere["manifest_sha256"] == digest
        and sphere["archive_sha256"] == reg["archive_sha256"]
        and list(s.poles) == sphere["poles"],
        "Different cone",
    )
    overlap = {}
    for r in (2, 4, 6, 8):
        face = s.reverse[0, r]
        packet = next(t for t in sphere["readings"] if t["face"] == face)
        owners = [z for z, _ in rim(s, face)]
        require(set(owners) == set(packet["packet"]), "Different receiving ring")
        overlap[str(face)] = dict(
            packet=owners,
            reported_inward={q: packet["tags"][q]["inward"] for q in ("-3", "1", "0")},
        )
    return dict(
        level=4,
        seed=SEED,
        release=manifest["release"],
        manifest_sha256=digest,
        archive_sha256=reg["archive_sha256"],
        packet_overlap=overlap,
    )


def continuum(p):
    # Conditional transfer into the separate long-wave calculation.
    k = images(576)[0][3]
    a = factor(float(p))
    return dict(
        p=str(p),
        angular=round(a, 12),
        limit={
            str(q): float(f"{u * G * exp(-u * k) * a / 192:.10g}")
            for q in (-3, 1, 0)
            for u in (q * q / (4 * KAPPA),)
        },
    )


def run():
    s = Survey(4)
    source = receipt(s)
    det = Detector(s)
    co, flat = charts(s)
    records = [panel(s, det, patch) for patch in (co, flat)]
    # Same shorter arc and same angular sectors at the two endpoints.
    # This differs from matching the offset from the opposite ring station.
    equal = trial(det, flat[0][0], flat[4][2], flat[4][10])
    other = records[0]["trials"][-1]
    require(
        equal["forecast"]["first"] == other["forecast"]["first"]
        and equal["opening_degrees"] == other["opening_degrees"],
        "Shorter arc control",
    )
    parked = det.parked(9, 295)
    require(
        parked["first"] == 8
        and abs(
            parked["magnetic"]
            - float(Q(records[0]["trials"][5]["forecast"]["magnetic"]))
        )
        < 1e-11,
        "Different marked time with the parked charge",
    )
    return dict(
        source=source,
        charts=records,
        shorter_arc_control=equal,
        parked=parked,
        chart_sha256=det.digests,
        counter=UNIT,
        trigger=THRESHOLD,
        hands=dict(
            seed=SEED_HAND,
            queries=det.banks,
            limit=MAX_BANKS,
            shots=hands.SHOTS,
            tail=hands.TAIL,
        ),
        ideal_cone=[continuum(Q(rec["p"])) for rec in records],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    result = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(
            (HERE / "measurements.json").read_text() == result, "New cone observations"
        )
        print(
            "Verified both polygons, reciprocal hand records, angular sweeps and parked-copy comparison."
        )
    else:
        print(result, end="")
