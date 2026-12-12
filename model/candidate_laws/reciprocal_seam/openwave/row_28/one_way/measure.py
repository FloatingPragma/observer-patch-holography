"""Service stamps, detector intervals and freely falling comparison clocks."""

import argparse
import json
from decimal import Decimal as D, localcontext
from hashlib import sha256
from itertools import combinations
from math import asin, atan2, log, pi, remainder, sqrt, tau
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "comoving_echo/results.json"
SOURCE_HASH = "657dda9a378dc350ea17123a28323dc144eb6e47ff68b8bba32cce6d9fad0cd6"
MANIFESTS = {
    "level13": "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45",
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
}
RELEASE = "20261203-electric-seams-v1"
SCALE = (5 - sqrt(5)) * pi / 12
PI = D("3.14159265358979323846264338327950288419716939937510")


def need(test, reason):
    if not test:
        raise ValueError(reason)


def arrivals(h, stamps):
    """Comoving vacuum control. Set the proper light time at launch 35 to one."""
    with localcontext() as ctx:
        ctx.prec = 300
        times = []
        for s in map(D, stamps):
            if h == 0:
                times.append(s + 1)
            else:
                remaining = 1 - (1 - (-h).exp()) * (h * (s - 35)).exp()
                need(remaining > 0, "Source outside optical horizon")
                times.append(s - remaining.ln() / h)
        return times


def second(times, triple):
    i, j, k = triple
    with localcontext() as ctx:
        ctx.prec = 175
        return times[i] + times[k] - 2 * times[j]


def phases(clicks, shots):
    values = []
    for cosine, sine in clicks:
        angle = atan2(6 * sine - shots, 6 * cosine - shots)
        if values:
            angle = values[-1] + remainder(angle - values[-1], tau)
            need(0 < angle - values[-1] < pi, "Ambiguous advance")
        values.append(angle)
    return values


def record():
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    need(sha256(raw).hexdigest() == SOURCE_HASH, "Wrong beacon acquisition")
    need(data["release"] == RELEASE and data["runs"].keys() == MANIFESTS.keys(), "Unmatched release")
    shots = data["clock_trials_per_quadrature"]
    error = asin(sqrt(log(2 * 780 / .01) / shots) * 4 * sqrt(3))
    need(abs(error - data["phase_error_radians"]) < 1e-14, "Detector allowance")
    result = {"source_sha256": SOURCE_HASH, "release": RELEASE,
              "phase_allowance": round(error, 12), "observations": {}}
    for name, run in data["runs"].items():
        manifest = MANIFESTS[name]
        need(run["manifest_sha256"] == manifest, "Wrong enrolled chart")
        slot0, = [r for r in run["routes"] if r["slot"] == 0]
        stamps = [s for s, _, _ in slot0["challenges"]]
        need(stamps == [9, 18, 27, 35, 44, 53, 61], "Launch sequence")
        triples = [t for t in combinations(range(len(stamps)), 3) if second(stamps, t) == 0]
        need(len(triples) == 4, "Equal spacing")
        routes = []
        for route in run["routes"]:
            starts, stops, replies = zip(*route["challenges"], strict=True)
            need(list(starts) == stamps and all(u == s+1 for s, u in zip(starts, stops, strict=True)),
                 "Identity of accepted messages")
            differences = [second(stops, t) for t in triples]
            need(not any(differences), "Exact equal spacing")
            routes.append({"beacon": route["beacon"], "slot": route["slot"],
                           "acceptances": stops, "second_differences": differences,
                           "missing_returns": replies.count(None)})
        remote = phases(run["remote_hand_clicks"], shots)
        local = [phases(x, shots) for x in run["hand_clicks"]]
        need(all(len(x) == 65 for x in [*local, remote]), "Phase window")
        # Test both central calibrations, without using a reply stamp.
        sender_error = max(abs(hand[i] - duty * SCALE * i)
                           for duty, hand in enumerate(local, 1) for i in stamps)
        need(sender_error < error, "Emission dates")
        observed = [remote[s+1] for s in stamps]
        data_diffs = [round(second(observed, t), 11) for t in triples]
        need(max(map(abs, data_diffs)) < 4 * error, "Finite precision")
        level = 13 if name == "level13" else 202
        h_area = (4 * PI / (20 * D(4)**level * D("1.6309682414"))).sqrt()
        controls = {}
        for label, h in (("flat", D(0)), ("area_if_one_Planck_tick", h_area),
                         ("slow", D(".0001")), ("fast", D(".002"))):
            dates = arrivals(h, stamps)
            diffs = [second(dates, t) for t in triples]
            need(all(v > 0 if h else v == 0 for v in diffs), "Geodesic sign")
            residual = max(abs(float(u)*SCALE - m) for u, m in zip(dates, observed, strict=True))
            need((residual < error) == (label != "fast"), "Finite timing control")
            controls[label] = {
                "H_per_tick": str(h), "max_remote_error_rad": round(residual, 12),
                "in_remote_boxes": residual < error,
                "reception_second_difference_ticks": [format(v, ".10E") if v else "0" for v in diffs],
                "widest_curvature_resolved": float(diffs[1]) * SCALE > 4 * error}
        result["observations"][name] = {
            "manifest_sha256": manifest, "launches": stamps, "routes": routes,
            "equally_spaced_launches": [[stamps[i] for i in t] for t in triples],
            "sender_max_error_rad": round(sender_error, 12),
            "slot0_measured_second_difference_rad": data_diffs, "comparisons": controls}
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    data = record()
    payload = json.dumps(data, indent=2) + "\n"
    path = HERE / "dates.json"
    if args.create:
        with path.open("x") as out:
            out.write(payload)
    need(path.read_text() == payload, "Record drift")
    for chart, obs in data["observations"].items():
        print(chart, obs["slot0_measured_second_difference_rad"])
        for label, prediction in obs["comparisons"].items():
            print(label, prediction["max_remote_error_rad"],
                  prediction["reception_second_difference_ticks"][1])
