"""Glue complete recorded pasts before testing a faithful fixed-geometry interpretation."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import combinations
import gzip
import json
from pathlib import Path

from .....experiments.causal_order import versioned_repair as kernel
from ....row_26.guard_reconstruction import sphere_transfer as st

HERE = Path(__file__).resolve().parent
OUT = HERE / "shared-order.json"
SAMPLE = HERE / "material-neighbours.json"
ORDER = HERE.parents[3] / "observer_tests/causality/observer-past-order.json.gz"
A, B, CENTRAL = 1597151115, 1597151117, 1597151118
GATES = ((B, 1, A, 3), (B, 2, A, 5), (A, 0, B, 2), (A, 4, B, 5))


def aperture(archive):
    samples = []
    for cut, expected in st.MANIFESTS.items():
        run = archive / cut
        assert sha256((run / "manifest.json").read_bytes()).hexdigest() == expected
        row = st.mounted_rows(archive, int(cut.split("-r")[1]))
        at = st.services(row)

        @cache
        def datum(u):
            peers, rec = row(u)
            enrolled = at(u)
            slots = [(i, p) for i, p in enumerate(peers) if p in enrolled]
            return int(rec[0]), slots

        reporters = [CENTRAL, *(v for _, v in datum(CENTRAL)[1])]
        included = set()
        for owner, depth in [(A, 5), (B, 5), *((o, 8) for o in reporters)]:
            reached = {owner}
            layer = {owner}
            for _ in range(depth):
                layer = {v for x in layer for _, v in datum(x)[1]} - reached
                reached.update(layer)
            included.update(reached)
        samples.append([[u, *datum(u)] for u in sorted(included)])
    assert samples[0] == samples[1]
    return dict(
        release="20261203-electric-seams-v1",
        manifests_sha256=st.MANIFESTS,
        sampled=samples[0],
    )


def history(sample):
    owners = [u for u, _, _ in sample["sampled"]]
    ids = {u: i for i, u in enumerate(owners)}
    full = {u: dict(peers) for u, _, peers in sample["sampled"]}
    ports = [[(s, ids[v]) for s, v in full[u].items() if v in ids] for u in owners]
    loads = [load for _, load, _ in sample["sampled"]]
    words, _, _ = kernel.run(ports, loads, "descending", reference_digest=False)

    def parents(e, policy):
        u, version = e
        if version == 0:
            return set()
        snap = words[ids[u]][version]
        parents = {(u, version - 1)}
        assert snap.added
        if policy == "credited":
            for slot, peer, previous, mask in snap.deliveries:
                assert (
                    mask and owners[peer] == full[u][slot] and previous == version - 1
                )
                parents.add((owners[peer], previous))
        else:
            # Every consulted physical neighbour must be in the surveyed
            # aperture and have that actual preceding snapshot available.
            for peer in full[u].values():
                assert len(words[ids[peer]]) >= version
                parents.add((peer, version - 1))
        return parents

    return full, parents


def past(tip, policy, parents):
    links = {}
    pending = [tip]
    while pending:
        e = pending.pop()
        if e not in links:
            links[e] = parents(e, policy)
            pending.extend(links[e])
    return links


def closure(links):
    result = {}
    for e in sorted(links, key=lambda v: (v[1], v[0])):
        assert all(p[1] + 1 == e[1] for p in links[e])
        result[e] = {e}.union(*(result[p] for p in links[e]))
    return result


def merged(views):
    joined = {}
    for view in views:
        for event, prev in view.items():
            if event in joined:
                assert joined[event] == prev
            joined[event] = prev
    order = closure(joined)
    for view in views:
        local = closure(view)
        assert all(order[e] == local[e] for e in view)
    return joined, order


def sign_flags(order):
    assert not any((y, j) in order[x, i] for x, i, y, j in GATES)
    return [(x, i) in order[y, j] for x, i, y, j in GATES]


def deletion_controls():
    # Positive affine gains, stationary stations and one symmetric flight time.
    # Each chart realises exactly three of the four signed comparisons.
    desired = [1, 0, 1, 0]
    controls = []
    for omitted, (a, b, distance, start_b) in enumerate(
        [(1, 1, 3, 1), (1, 1, 1, -1), (1, 3, 6, -6), (1, 3, 1, -1)]
    ):
        delta = [
            3 * a - (start_b + b),
            5 * a - (start_b + 2 * b),
            start_b + 2 * b,
            start_b + 5 * b - 4 * a,
        ]
        signed = [int(dt >= distance) - int(-dt >= distance) for dt in delta]
        assert [i for i in range(4) if signed[i] != desired[i]] == [omitted]
        controls.append(
            dict(
                omitted_gate=omitted + 1,
                gain_A=a,
                gain_B=b,
                origin_A=0,
                origin_B=start_b,
                distance=distance,
                signed=signed,
            )
        )
    return controls


def pair_chart(nodes, order, station_times, separation):
    failures = []
    for e, f in combinations(sorted(nodes), 2):
        delta = station_times[f[0]][f[1]] - station_times[e[0]][e[1]]
        distance = 0 if e[0] == f[0] else separation
        actual = int(e in order[f]) - int(f in order[e])
        mapped = int(delta >= distance) - int(-delta >= distance)
        if actual != mapped:
            failures.append([e, f, actual, mapped])
    return failures


def compare(owners, tips, policy, parents, archive_order):
    views = [past(t, policy, parents) for t in tips]
    joined, order = merged(views)
    common = set.intersection(*(set(g) for g in views))
    if policy == "credited":
        assert all(archive_order[e] == prev for e, prev in joined.items())
    summaries = dict(
        local_events=[len(g) for g in views],
        intersection=len(common),
        union=len(joined),
        common_direct_edges=sum(len(joined[e]) for e in common),
        union_direct_edges=sum(map(len, joined.values())),
        union_strict_comparisons=sum(len(prior) - 1 for prior in order.values()),
        compared_predecessor_sets=True,
        all_edges_raise_local_version_by_one=True,
    )
    seen = set().union(*(set(combinations(sorted(view), 2)) for view in views))
    total = len(joined) * (len(joined) - 1) // 2
    # Any comparable pair has its earlier event in the past containing its later one.
    assert (
        sum(
            1
            for e, prior in order.items()
            for p in prior
            if p != e and tuple(sorted((p, e))) not in seen
        )
        == 0
    )
    summaries["union_pairs_first_decided_between_views"] = total - len(seen)
    flags = sign_flags(order)
    summaries["four_relations_on_union"] = flags
    summaries["witness_events_in_total_intersection"] = sum(
        e in common
        for e in {(x, i) for x, i, _, _ in GATES} | {(y, j) for _, _, y, j in GATES}
    )
    if owners == (A, B):
        local_pairs = [{e for e in view if e[0] in owners} for view in views]
        nodes = set.union(*local_pairs)
        affine = {o: [2 * j for j in range(6)] for o in owners}
        # Stationary affine control uses registered graph separation two for
        # all consultations. At tick gain two, distance three also classifies it.
        fails = [pair_chart(s, order, affine, 3) for s in local_pairs]
        joined_fails = pair_chart(nodes, order, affine, 3)
        assert all(not f for f in fails)
        nonlinear = {A: [3, 7, 11, 15, 19, 21], B: [0, 4, 14, 18, 22, 26]}
        new_pairs = set(combinations(sorted(nodes), 2)) - set().union(
            *(set(combinations(sorted(v), 2)) for v in local_pairs)
        )
        summaries["two_writer_pairs_first_decided_between_views"] = len(new_pairs)
        if policy == "credited":
            assert flags == [True, False, True, False] and joined_fails
            assert not pair_chart(nodes, order, nonlinear, 9)
        else:
            assert flags == [True, True, True, False] and not joined_fails
        summaries.update(
            two_writer_events=[len(s) for s in local_pairs],
            two_writer_common=len(set.intersection(*local_pairs)),
            two_writer_merged_pairs=len(nodes) * (len(nodes) - 1) // 2,
            same_affine_chart_local_failures=[len(f) for f in fails],
            same_affine_chart_union_failures=joined_fails,
            stationary_control_times=nonlinear if policy == "credited" else affine,
            stationary_control_distance=9 if policy == "credited" else 3,
        )
    return summaries


def run(sample):
    graph, parents = history(sample)
    raw = gzip.decompress(ORDER.read_bytes())
    ref = json.loads(raw)
    nodes = list(map(tuple, ref["events_owner_offset_and_version"]))
    archive_order = {n: set() for n in nodes}
    for p, e in ref["covers_earlier_later_indices"]:
        archive_order[nodes[e]].add(nodes[p])
    second = (CENTRAL, *graph[CENTRAL].values())
    experiments = {}
    for name, owners, version in [
        ("two_station", (A, B), 5),
        ("four_later", second, 8),
    ]:
        tips = [(o, version) for o in owners]
        reports = {
            p: compare(owners, tips, p, parents, archive_order)
            for p in ("credited", "all_consultations")
        }
        if name == "four_later":
            assert reports["credited"]["witness_events_in_total_intersection"] == 7
        experiments[name] = {"tips": tips, **reports}
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        sampled_rows=len(sample["sampled"]),
        material_sample_sha256=sha256(SAMPLE.read_bytes()).hexdigest(),
        independently_compared_credited_order_sha256=sha256(raw).hexdigest(),
        witness_directed_pairs=GATES,
        four_gate_deletion_controls=deletion_controls(),
        experiments=experiments,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable exact checks")
    if args.write and not args.archive:
        cli.error("--write requires --archive")
    if args.archive:
        text = json.dumps(aperture(args.archive), separators=(",", ":")) + "\n"
        if args.write:
            SAMPLE.write_text(text)
        elif text != SAMPLE.read_text():
            raise SystemExit("Different enrolled material rows")
    result = json.dumps(run(json.loads(SAMPLE.read_bytes())), indent=2) + "\n"
    if args.write:
        OUT.write_text(result)
    elif result != OUT.read_text():
        raise SystemExit("Different local or glued comparisons")
    print(
        "Verified two complete native pasts, four later common witnesses and both reading policies."
    )
