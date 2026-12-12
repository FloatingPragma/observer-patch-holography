"""Transfer two signed pulse columns to the other three optical surveys."""

import argparse
from hashlib import sha256
import json

from .aperture_wedge import (
    ARCHIVE,
    HERE,
    incident,
    instrument,
    minors,
    pulse,
    require,
    sphere_chart,
)


def signed_loop(chart, face):
    return tuple(sorted((*chart.seams[i], s) for i, s in chart.curl[face].items()))


def held(panel):
    x = panel["center"]
    y, b, c = panel["priority"]
    level = 1 if x == 59 else 2
    w, _ = instrument.release(level, x, ARCHIVE)
    arms = [x] + [int(a) for a in w["peers"][y] if a != x]
    charts = []
    candidates = []
    for absent in (y, b, c):
        m = instrument.enroll(w, x, absent)
        chart = sphere_chart(
            "held", "optical patch", m["peers"], m["back"], m["enrolled"]
        )
        charts.append(chart)
        # The outer pilot must pass through both spare contacts with no
        # amplitude on the radial one, on every setting of the aperture.
        adjacent = [
            {face for face, _ in chart.sides[chart.index[tuple(sorted((y, t)))]]}
            for t in arms[1:]
        ]
        pilot = {}
        for face in set.intersection(*adjacent):
            a = incident(chart, y, arms, pulse(chart, face)[0])
            if a[0] == 0 and a[1] * a[2] == -1:
                pilot[signed_loop(chart, face)] = face
        candidates.append(pilot)
    common = set.intersection(*(set(row) for row in candidates))
    require(len(common) == 1, "No unique unchanged outer pilot")
    pilot = next(iter(common))
    answer = []
    for k, chart in enumerate(charts):
        face = candidates[k][pilot]
        a = incident(chart, y, arms, pulse(chart, face)[0])
        results = []
        for method in panel["optical"]["loop_tests"]:
            j, _, s = method["rules"][k]
            require(
                signed_loop(chart, j) == tuple(map(tuple, method["launch"])),
                "Different pulse",
            )
            start, end = pulse(chart, j)
            require(
                not any(incident(chart, y, arms, start)), "Unmarked initial overlap"
            )
            response = [18 * t for t in incident(chart, y, arms, end)]
            detector = minors(a, response)
            direct = 18 * chart.reading(end, *method["receiver"])
            require(
                abs(direct) > 0 and s * direct > 0, "External receiver sign changed"
            )
            area = 2 * s / direct
            require(
                area == panel["optical"]["masks"][k]["area_in_pilot_units"],
                "Different area",
            )
            require(all(1 + abs(d) == area for d in detector), "Unpredicted area")
            results.append((response, detector))
        require(results[0] == results[1], "Held pulse mismatch")
        v, d = results[0]
        answer.append(
            dict(
                closed=panel["priority"][k],
                pilot_face=face,
                first=list(map(str, a)),
                second=list(map(str, v)),
                minors=list(map(str, d)),
                area=int(area),
            )
        )
    return dict(
        level=level,
        manifest_sha256=instrument.run.MANIFESTS[level],
        journal_sha256=instrument.JOURNALS[level],
        center=x,
        receiver=y,
        incident_from=arms,
        readings=answer,
    )


def run():
    data = (instrument.HERE / "measurements.json").read_bytes()
    panels = json.loads(data)["panels"]
    require(
        [(p["center"], p["priority"][0]) for p in panels]
        == [(59, 57), (59, 58), (59, 56), (22, 9)],
        "Wrong aperture panel",
    )
    return dict(
        input_sha256=sha256(data).hexdigest(),
        probes=[held(p) for p in panels],
        determinant_checks=4 * 3 * 2 * 3,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(
            data == (HERE / "held-wedge.json").read_text(),
            "Changed aperture comparison",
        )
        print("Verified 72 two-channel determinants on four marked apertures")
    else:
        print(data, end="")
