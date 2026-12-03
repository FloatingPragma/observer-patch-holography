"""Follow signed, reciprocal electric phase records between the two frozen OW-12 endpoints."""

import argparse
from collections import defaultdict, deque
from fractions import Fraction as F
import json
from pathlib import Path

from ...electric import ElectricField
from .blind_winding import ARCHIVE, Chart, HERE, PREDICTION, RECEIPT, digest, incidence


OUT = HERE / "observer-path-certificates.json"
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
FIELD = "b159e8827f7ee48074b675552b75b889a040a27a3f76050be7c696f2bf94e4ea"
FORECAST = "5a3f8adcc58c97a26b421d1dc589257cac07cbc917ac3cbbe568a2920b76a874"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def gap(turn):
    """Distance in turns to the nearest trivial character."""
    phase = turn % 1
    return min(phase, 1 - phase)


def local_readings(field, edges):
    """Each endpoint reads outward in its own orientation on the same replay version."""
    copies = defaultdict(dict)
    for u, v in edges:
        left, right = F(field.read(u, v), 3), F(field.read(v, u), 3)
        require(left == -right, "Facing local electrode copies disagree")
        copies[u][v], copies[v][u] = left, right
    return copies


def follow(copies, start, finish, threshold, omit_gate, positive=False):
    """Flood through local reports, retain the first accepted predecessor for each owner."""
    parents = {start: None}
    frontier = deque([start])
    while frontier:
        u = frontier.popleft()
        for v, turn in sorted(copies[u].items()):
            if v in parents or gap(turn) < threshold or positive and turn <= 0:
                continue
            if omit_gate and u == start and v == finish:
                continue
            parents[v] = u
            if v == finish:
                owners = [v]
                while owners[-1] != start:
                    owners.append(parents[owners[-1]])
                return owners[::-1]
            frontier.append(v)
    return None


def widest(copies, start, finish, omit_gate=False, positive=False):
    """Select the route having the largest guaranteed margin from a whole turn on every hop."""
    margins = sorted(
        {gap(t) for ports in copies.values() for t in ports.values() if t % 1},
        reverse=True,
    )
    for margin in margins:
        owners = follow(copies, start, finish, margin, omit_gate, positive)
        if owners:
            turns = [copies[u][v] for u, v in zip(owners, owners[1:])]
            require(min(map(gap, turns)) == margin, "Route margin mismatch")
            return {
                "rows": owners,
                "outward_turns": list(map(str, turns)),
                "peer_turns": [str(copies[v][u]) for u, v in zip(owners, owners[1:])],
                "margin_turns": str(margin),
            }
    return None


def classify(copies, start, finish, expected):
    totals = {u: sum(ports.values(), F()) for u, ports in copies.items()}
    require(
        totals == {u: expected.get(u, F()) for u in totals},
        "Unexpected endpoint or missing balance",
    )
    charged = set(u for u, x in totals.items() if x % 1)
    path = widest(copies, start, finish)
    result = bool(path and charged == {start, finish})
    return result, path


def geometry(chart, edges):
    records = []
    for u, v in edges:
        slots = [s for s in range(3) if int(chart.graph[u, s]) == v]
        require(len(slots) == 1, "Ambiguous local port")
        peer, back = chart.follow(u, slots[0])
        require(peer == v, "Foreign edge")
        records.append([u, slots[0], v, back])
    return records


def acquisition(kind, chart, forecast, previous):
    start, finish = forecast["source_row"], forecast["receiver_row"]
    target_turn = F(forecast["predicted_turns_after_booking"]["source"])
    expected = {start: target_turn, finish: -target_turn}
    output = []
    for apt, faces in zip(
        previous["apertures"], forecast["face_apertures"], strict=True
    ):
        edges = [tuple(e) for e in apt["edges"]]
        C = incidence(edges, faces)
        opening = list(map(F, apt["opening_field_thirds"]))
        static = list(map(F, apt["same_charge_curl_free_thirds"]))
        pulse = [F(v) for v in C[:, 0]]
        apert = {
            "faces": len(faces),
            "gateways_row_slot_peer_reverse": geometry(chart, edges),
            "settings": [],
        }
        for old in apt["settings"]:
            h = F(old["step"])
            d = h.denominator
            require(
                h == F(1, d) and old["held_out_time"] == "1",
                "Unexpected sampling clock",
            )
            native, dressed, circulating = (
                ElectricField(edges, dict(zip(edges, values, strict=True)), faces=faces)
                for values in (opening, static, pulse)
            )
            snapshots = []
            controls = {
                "dressing_linked": 0,
                "circulation_path": 0,
                "circulation_charged_path": 0,
            }
            # Independent edge incidence recurrence; it never reads the evolving native field object.
            oracle = C[:, 0].copy()
            oracle[:] = opening
            previous_oracle = None
            for tick in range(d + 1):
                copies = local_readings(native, edges)
                require(
                    [copies[u][v] * 3 for u, v in edges] == list(oracle),
                    "Native and incidence recurrence differ",
                )
                linked, path = classify(copies, start, finish, expected)
                require(
                    linked == (kind == "fractional"),
                    "Missing endpoint connection or false endpoint",
                )
                dress_linked, dress_path = classify(
                    local_readings(dressed, edges), start, finish, expected
                )
                require(
                    [F(dressed.read(*e)) for e in edges] == static,
                    "Static control evolves",
                )
                controls["dressing_linked"] += dress_linked
                loop_linked, loop_path = classify(
                    local_readings(circulating, edges), start, finish, {}
                )
                require(
                    not loop_linked, "Neutral circulation misidentified as endpoint"
                )
                controls["circulation_path"] += bool(loop_path)
                controls["circulation_charged_path"] += loop_linked
                row = {
                    "tick": tick,
                    "time": str(tick * h),
                    "endpoint_link": linked,
                    "direct_turn": str(copies[start][finish]),
                    "phase_active_seams": sum(bool(copies[u][v] % 1) for u, v in edges),
                }
                if path:
                    row["widest_path"] = path
                    row["bypass_path"] = widest(copies, start, finish, omit_gate=True)
                    directed = widest(copies, start, finish, positive=True)
                    row["positive_lift_rows"] = directed["rows"] if directed else None
                snapshots.append(row)
                if tick == 0:
                    controls["dressing_path"] = dress_path
                    controls["initial_neutral_loop_path"] = loop_path
                if tick < d:
                    next_oracle = oracle - h * h * (C @ (C.T @ oracle))
                    if previous_oracle is not None:
                        next_oracle += oracle - previous_oracle
                    previous_oracle, oracle = oracle, next_oracle
                    for field in (native, dressed, circulating):
                        field.step(h)
            require(
                list(map(str, oracle)) == old["all_seams_thirds"],
                "Frozen held-out record differs",
            )
            require(
                controls["dressing_linked"] == (d + 1 if target_turn else 0),
                "Stationary detector failed",
            )
            for _ in range(d):
                native.step(h, inverse=True)
            require(
                [F(native.read(*e)) for e in edges] == opening,
                "Opening field was not recovered",
            )
            apert["settings"].append(
                {"step": str(h), "snapshots": snapshots, "checks": controls}
            )
        output.append(apert)
    return {
        "initiator": {
            "row": start,
            "offset": int(chart.arrays["keys.u64"][start, 0]),
            "turn": str(target_turn),
        },
        "partner": {
            "row": finish,
            "offset": int(chart.arrays["keys.u64"][finish, 0]),
            "turn": str(-target_turn),
        },
        "apertures": output,
    }


def run(archive):
    require(
        digest(RECEIPT) == FIELD and digest(PREDICTION) == FORECAST,
        "Frozen witness or field record differs",
    )
    prior = json.loads(RECEIPT.read_bytes())
    pred = json.loads(PREDICTION.read_bytes())
    require(
        pred["native_manifest_sha256"] == MANIFEST
        and prior["prediction_sha256"] == FORECAST,
        "Run identity mismatch",
    )
    chart = Chart(archive, MANIFEST)
    cases = {
        k: acquisition(k, chart, w, prior["cases"][k])
        for k, w in pred["witnesses"].items()
    }
    settings = [s for ap in cases["fractional"]["apertures"] for s in ap["settings"]]
    snapshots = [s for setting in settings for s in setting["snapshots"]]
    nulls = [
        s
        for a in cases["zero"]["apertures"]
        for setting in a["settings"]
        for s in setting["snapshots"]
    ]
    min_margin = min(F(s["widest_path"]["margin_turns"]) for s in snapshots)
    return {
        "release": "20261203-electric-seams-v1",
        "run": "level202-r7904",
        "native_manifest_sha256": MANIFEST,
        "field_receipt_sha256": FIELD,
        "predicted_witnesses_sha256": FORECAST,
        "measurement": "Commissioned finite field apertures on the fixed native booking geometry. Parked exterior seams contribute zero; interior compensators cancel on the owner interface. Each tick labels paired outward readings on a matched replay. The two facing readings access the native shared seam register.",
        "reader": "Test each local outgoing turn against a whole number of turns, retain reciprocal nontrivial comparisons and check the source and partner's signed enclosures. On each route the two copies sum to zero. The reported signed hop values can differ along a route. Endpoints need opposite winding; a connected neutral circulation alone fails this criterion.",
        "resolution": "Exact rational comparisons in the registered finite reader. The widest-path margin is the largest minimum distance to an integer along a candidate route, in turns. A uniform absolute per-hop error strictly below that distance preserves the nontriviality of these recorded hops; the separate matter and signed-enclosure calibration is still needed.",
        "temporal_scope": "Each path joins same-version observer reports, and different ticks may use different paths. Counts pool three step sizes and three apertures and include the repeated opening on each setting. These are measurements of a finite replay; no tag or travel time for a material excitation is inferred.",
        "summary": {
            "fractional_snapshots": len(snapshots),
            "fractional_links": sum(s["endpoint_link"] for s in snapshots),
            "zero_snapshots": len(nulls),
            "zero_links": sum(s["endpoint_link"] for s in nulls),
            "post_opening_snapshots": sum(s["tick"] > 0 for s in snapshots),
            "post_opening_bypasses": sum(
                bool(s.get("bypass_path")) for s in snapshots if s["tick"]
            ),
            "positive_lift_routes": sum(
                bool(s.get("positive_lift_rows")) for s in snapshots
            ),
            "worst_widest_margin_turns": str(min_margin),
            "stationary_dressing_links": sum(
                s["checks"]["dressing_linked"] for s in settings
            ),
            "neutral_circulation_routes_between_tagged_rows": sum(
                s["checks"]["circulation_path"] for s in settings
            ),
            "neutral_circulation_with_charged_endpoints": sum(
                s["checks"]["circulation_charged_path"] for s in settings
            ),
        },
        "cases": cases,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run(args.archive)
    text = json.dumps(result, indent=2) + "\n"
    if args.verify:
        require(OUT.read_text() == text, "Observer path certificate receipt differs")
    else:
        OUT.write_text(text)
    print(json.dumps(result["summary"], indent=2))
