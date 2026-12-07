"""Read two identifiable journal marks and a separately booked, signed electric front."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_28.comoving_echo.shared_order.calibration import measure as clock

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
O, A = clock.O, clock.A  # noqa: E741 -- observer O in the clock records
SECOND = 7
LAUNCH = (O, 1597151113)
TAP = (A, 1597150785)
SOURCE = (1597150796, 1597150790)
NEGATIVE, SPARE = 1597151119, 1597151117
DOMAIN = clock.m.HERE / "einstein_domain/readings.json"


def charts(sample):
    graph = {u: dict(ports) for u, _, ports in sample["sampled"]}
    edges = {
        tuple(sorted((u, v)))
        for u, ports in graph.items()
        for v in ports.values()
        if v in graph
    }
    faces = set()
    for u, ports in graph.items():
        for slot in ports:
            seen, ring = set(), []
            key = (u, slot)
            while key not in seen:
                a, s = key
                if a not in graph or s not in graph[a]:
                    break
                target = graph[a][s]
                if target not in graph:
                    break
                back = next(k for k, value in graph[target].items() if value == a)
                seen.add(key)
                ring.append(a)
                key = (target, (back + 1) % 3)
            if key == (u, slot) and ring:
                assert len(ring) in (5, 6)
                i = ring.index(min(ring))
                faces.add(tuple(ring[i:] + ring[:i]))
    return graph, sorted(edges), sorted(faces)


def journal(sample):
    rows = sample["sampled"]
    owners = [u for u, _, _ in rows]
    lookup = {u: i for i, u in enumerate(owners)}
    ports = [[(k, lookup[v]) for k, v in links if v in lookup] for _, _, links in rows]

    def replay(overrides):
        loads = [overrides.get(u, v) for u, v, _ in rows]
        words, _, _ = clock.m.kernel.run(
            ports, loads, "descending", reference_digest=False
        )
        return {u: words[lookup[u]] for u in (O, A)}

    base = replay({})
    tags = []
    outputs = []
    for launch in (0, SECOND):
        sender = base[O][launch]
        hit = base[A][launch + 1]
        slot, _, ver, mask = next(d for d in hit.deliveries if d[1] == lookup[O])
        assert ver == launch
        bits = sender.added & mask
        tag = owners[(bits & -bits).bit_length() - 1]
        assert bits and not base[A][launch].known & (1 << lookup[tag])
        tags.append(tag)
        outputs.append(
            {
                "origin": tag,
                "opening_load": rows[lookup[tag]][1],
                "first_seen_at_O": launch,
                "first_seen_at_A": launch + 1,
                "receiving_slot": slot,
            }
        )
    for a in range(3):
        for b in range(3):
            raw = replay(dict(zip(tags, (a, b))))
            for mark, v in zip(outputs, (a, b)):
                bit = 1 << lookup[mark["origin"]]
                for owner, time in (
                    (O, mark["first_seen_at_O"]),
                    (A, mark["first_seen_at_A"]),
                ):
                    assert time == next(
                        i for i, r in enumerate(raw[owner]) if r.known & bit
                    )
                    record = raw[owner][time]
                    assert (
                        int(bool(record.one & bit)) + 2 * int(bool(record.two & bit))
                        == v
                    )
                hit = raw[A][mark["first_seen_at_A"]]
                assert any(
                    s == mark["receiving_slot"]
                    and p == lookup[O]
                    and ver == mark["first_seen_at_O"]
                    and m & bit
                    for s, p, ver, m in hit.deliveries
                )
    return {"distinct_payload_pairs": 9, "marks": outputs}


def electric(graph, edges, faces):
    def undirected(ring):
        return {
            tuple(sorted((x, ring[(i + 1) % len(ring)]))) for i, x in enumerate(ring)
        }

    common = [
        f for f in faces if {tuple(sorted(LAUNCH)), tuple(sorted(TAP))} <= undirected(f)
    ]
    assert len(common) == 1 and tuple(sorted(SOURCE)) in undirected(common[0])
    stocks = dict.fromkeys(graph, 4)
    for u in (LAUNCH[1], SOURCE[0], SPARE):
        stocks[u] = 1
    stocks[NEGATIVE] = 5
    # Balance every charged port in the initial state by a certified seam path.
    initial_flux = Counter()
    for positive in (LAUNCH[1], SOURCE[0], SPARE):
        queue = deque([(positive,)])
        visited = {positive}
        while queue and queue[0][-1] != NEGATIVE:
            path = queue.popleft()
            for v in graph[path[-1]].values():
                if v in graph and v not in visited:
                    visited.add(v)
                    queue.append((*path, v))
        path = queue[0]
        for u, v in zip(path, path[1:]):
            initial_flux[tuple(sorted((u, v)))] += 1 if u < v else -1

    def series(active_faces, source, launches, *, step=Q(1, 3)):
        field = ElectricField(edges, initial_flux, faces=active_faces)
        labels = stocks.copy()

        def compare(pair):
            u, v = pair
            term = swap_term(labels[u], labels[v], field.read(u, v))
            field.apply_term(u, v, term)
            labels[u], labels[v] = term.left, term.right

        if source:
            compare(SOURCE)
        out = []
        for n in range(10):
            if n in launches:
                compare(LAUNCH)
            assert field.divergence() == {
                u: CHARGE_THIRDS[labels[u]] for u in field.divergence()
            }
            out.append(field.read(*TAP))
            field.step(step)
        return out

    def mark(active_faces, source, launch, prior):
        marked = series(active_faces, source, [*prior, launch])
        sham = series(active_faces, source, prior)
        diff = [a - b for a, b in zip(marked, sham, strict=True)]
        first = next((i for i, v in enumerate(diff) if v), None)
        return first, [str(v) for v in diff]

    recs = []
    for arm in (False, True):
        for launch, prior in [(0, []), (SECOND, [0])]:
            first, trace = mark(faces, arm, launch, prior)
            missing, missing_trace = mark(
                [f for f in faces if f != common[0]], arm, launch, prior
            )
            recs.append(
                {
                    "source_swap": arm,
                    "launch": launch,
                    "first": first,
                    "signed_tag": trace[first],
                    "tap_difference": trace,
                    "first_without_common_face": missing,
                    "tap_difference_without_common_face": missing_trace,
                }
            )
            assert first == launch + 1
            assert missing is None or missing > first
    assert recs[0]["tap_difference"] == recs[2]["tap_difference"]
    assert recs[1]["tap_difference"] == recs[3]["tap_difference"]
    assert Q(recs[0]["signed_tag"]) == -Q(recs[1]["signed_tag"])
    background_change = [
        a - b for a, b in zip(series(faces, True, []), series(faces, False, []))
    ]
    assert any(background_change)
    first, late = mark(faces, True, 1, [])
    assert first == 2
    thresholds = {}
    for cutoff in (Q(1, 10), Q(1, 5)):
        trace = map(Q, recs[0]["tap_difference"])
        thresholds[str(cutoff)] = next(
            i for i, v in enumerate(trace) if abs(v) >= cutoff
        )
    assert thresholds == {"1/10": 1, "1/5": 2}
    first_steps = {}
    for h in (Q(1, 3), Q(1, 6), Q(1, 12)):
        detector = (
            series(faces, False, [0], step=h)[1] - series(faces, False, [], step=h)[1]
        )
        assert detector == h * h
        first_steps[str(h)] = str(detector)
    return {
        "booked_faces": len(faces),
        "first_at_threshold": thresholds,
        "first_update_signal_at_changed_curl_step": first_steps,
        "launch_seam": LAUNCH,
        "receiving_seam": TAP,
        "changed_source_seam": SOURCE,
        "shared_face": common[0],
        "trials": recs,
        "source_only_tap_difference": [str(v) for v in background_change],
        "delayed_launch_first": first,
        "delayed_launch_signed_reading": late[first],
    }


def run(archive=False):
    sample = json.loads(clock.m.SAMPLE.read_bytes())
    if archive:
        assert json.loads(json.dumps(clock.m.aperture(clock.m.st.DEFAULT))) == sample
    graph, edges, faces = charts(sample)
    reports = journal(sample)
    field = electric(graph, edges, faces)
    domain = json.loads(DOMAIN.read_bytes())
    assert domain["observer_tips"][0] == [O, 8]
    _, parents = clock.m.history(sample)
    for s in (0, SECOND):
        assert (O, s) in parents((A, s + 1), "credited")
    audit = json.loads(clock.CLOCK.read_bytes())["passive_instrument"]
    calibration = json.loads(clock.OUT.read_bytes())
    phase = {}
    for panel in audit["clock_panels"]:
        owner = panel["key_offset"]
        if (owner, panel["pulses_per_commit"]) in ((O, 2), (A, 1)):
            phase[owner] = clock.unwrap_clicks(
                panel["clicks"][:9], audit["independent_copies_per_quadrature"]
            )

    def span(owner, lo, hi):
        gain = calibration["gains"][str(owner)]
        return gain * (phase[owner][hi] - phase[owner][lo]), 2 * gain * audit[
            "simultaneous_99_percent_per_phase_error_radians"
        ]

    sent, err_s = span(O, 0, SECOND)
    received, err_r = span(A, 1, SECOND + 1)
    interval = [
        (received - err_r) / (sent + err_s),
        (received + err_r) / (sent - err_s),
    ]
    assert interval[0] < 1 < interval[1]
    stationary_predictions = {
        m["mass_length"]: str(1 / Q(m["inner_elapsed_over_outer_elapsed"]))
        for m in domain["metric_controls"]
    }
    assert all(
        interval[0] < float(Q(q)) < interval[1] for q in stationary_predictions.values()
    )
    return {
        "release": sample["release"],
        "manifests_sha256": sample["manifests_sha256"],
        "inputs_sha256": {
            str(p.relative_to(clock.m.HERE))
            if p in (clock.OUT, DOMAIN)
            else p.name: sha256(p.read_bytes()).hexdigest()
            for p in [clock.m.SAMPLE, clock.CLOCK, clock.OUT, DOMAIN]
        },
        "observer_offsets": [O, A],
        "journal": reports,
        "electric": field,
        "calibrated_interval": {
            "sent": sent,
            "received": received,
            "ratio_receiver_over_sender": received / sent,
            "simultaneous_box_at_fitted_gains": interval,
            "stationary_outer_over_inner_predictions": stationary_predictions,
        },
        "credited_pairs": [[[O, s], [A, s + 1]] for s in (0, SECOND)],
        "timelike_coordinate_slack_lower_bound": domain["certified_margin_bounds"][
            "timelike"
        ],
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    data = json.dumps(run(args.archive), indent=2) + "\n"
    if args.write:
        OUT.write_text(data)
    else:
        assert OUT.read_text() == data
    print(
        "Verified two early reports and two marked electric responses on the four-tip aperture."
    )
