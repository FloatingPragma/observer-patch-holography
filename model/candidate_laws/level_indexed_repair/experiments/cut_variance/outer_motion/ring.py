"""Exhaust every enrolled exterior launch from the existing paid source books."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parent
FREE = CUT / "exterior/free_probe"
sys.path.insert(0, str(FREE))
from survey import after_source, book, distances, load, path  # noqa: E402

SEEDS = (1499, 1500, 1501)
ARMS = {f"L{m}": ("location", m) for m in (0, 4, 8, 12)}
ARMS.update(P7=("present", 7), P11=("present", 11))
CONTRASTS = (
    ("L0", "L4"),
    ("L8", "L12"),
    ("L0", "L8"),
    ("L4", "L12"),
    ("P11", "L0"),
    ("P7", "L0"),
)


def prepare_books(seed):
    folder = CUT / "nested_sources" if seed == 1501 else CUT
    data = load(folder / f"books-202-{seed}.json.gz")
    sites = {int(h): row for h, row in data["sites"].items()}
    pairs, sink = data["sourcePairs"], data["sink"]
    assert pairs == [[0, 3], [2, 9], [4, 13], [6, 1]]
    graph = [()] * sink
    for h, row in sites.items():
        graph[h] = row["near"]
    dist = distances(graph, [0], sink)
    edge = max(dist[h] for h in [4, 13, 6, 1])
    assert edge == 7
    ring = sorted(h for h in sites if dist[h] == edge + 2)
    states, hands = {}, {}
    for key, (mode, mask) in ARMS.items():
        raw = book(data["modes"][mode]["runs"][str(mask)]["words"])
        expected = (
            [p[(mask >> i) & 1] for i, p in enumerate(pairs)]
            if mode == "location"
            else [p[0] for i, p in enumerate(pairs) if (mask >> i) & 1]
        )
        for h in sites:
            net = sum(1 if w & 7 < 3 else -1 for w in raw.get(h, b""))
            assert net == expected.count(h)
        states[key] = after_source(sites, raw)
        hands[key] = bytearray(sink)
        for h, row in states[key].items():
            hands[key][h] = row["hand"]
    return data, graph, dist, ring, edge, states, hands


def signature(graph, sink, depth, edge, left, right):
    """Stop at first changed exterior payer or its common boundary crossing."""
    for i, ((u, k), (v, j)) in enumerate(zip(left, right, strict=True)):
        assert u == v and depth[u] > edge
        payees = [graph[u][s] for s in (k, j)]
        if k != j:
            return dict(stop="fork", prior=i, payer=u, sides=[k, j], payees=payees)
        dst = payees[0]
        if dst == sink or depth[dst] <= edge:
            return dict(
                stop="absorbed" if dst == sink else "entered",
                prior=i,
                payer=u,
                sides=[k, j],
                payees=payees,
            )
    raise AssertionError(
        "An ordinary single excess must exit or reach the inner region"
    )


def summary(values):
    hist = Counter(values)
    return dict(
        n=len(values),
        deltaSum=sum(values),
        inward=sum(n for k, n in hist.items() if k < 0),
        equal=hist[0],
        outward=sum(n for k, n in hist.items() if k > 0),
        histogram={str(k): n for k, n in sorted(hist.items())},
    )


def exterior_dates(a, b, graph, sink, depth, edge, route, result):
    """On common contacts the identical extra local visits cancel exactly."""
    for step, (u, k) in enumerate(route):
        v = graph[u][k]
        if a[u]["credit"] != b[u]["credit"]:
            return False
        if step == result["prior"] and result["stop"] == "fork":
            break
        if a[u]["sent"][k] != b[u]["sent"][k]:
            return False
        if v != sink and depth[v] > edge and a[v]["credit"] != b[v]["credit"]:
            return False
        if step == result["prior"]:
            break
    return True


def survey(seed):
    data, graph, depth, ring, edge, states, hands = prepare_books(seed)
    sink = data["sink"]
    out = dict(radius=edge + 2, launchers=ring, contrasts={})
    for a, b in CONTRASTS:
        values = {
            s: []
            for s in (
                "first",
                "second",
                "dateMatchedSecond",
                "fork",
                "strictExteriorFork",
            )
        }
        counts, selected, checks = Counter(), {}, {}
        for h in ring:
            ra, rb = states[a][h], states[b][h]
            launch_dates_match = ra["credit"] == rb["credit"]
            counts["sameLaunchCredit"] += int(launch_dates_match)
            first = [graph[h][r["hand"]] for r in (ra, rb)]
            if sink in first:
                counts["firstHasAbsorber"] += 1
            else:
                values["first"].append(depth[first[1]] - depth[first[0]])
            if first[0] == first[1] != sink and ra["hand"] == rb["hand"]:
                v = first[0]
                assert v != h and depth[v] > edge
                matched_ordinal = ra["sent"][ra["hand"]] == rb["sent"][rb["hand"]]
                va, vb = states[a][v], states[b][v]
                matched_receipt = va["credit"] == vb["credit"]
                if matched_receipt:
                    assert va["hand"] == vb["hand"]
                counts["sameIncomingDoor"] += 1
                counts["sameIncomingOrdinal"] += int(matched_ordinal)
                counts["sameIncomingCredit"] += int(matched_receipt)
                next_pair = [graph[v][r["hand"]] for r in (va, vb)]
                if sink in next_pair:
                    counts["secondHasAbsorber"] += 1
                else:
                    delta = depth[next_pair[1]] - depth[next_pair[0]]
                    values["second"].append(delta)
                    if launch_dates_match and matched_ordinal and matched_receipt:
                        values["dateMatchedSecond"].append(delta)
                    counts["secondReachesBoundary"] += int(
                        min(depth[w] for w in next_pair) <= edge
                    )
            pair = [path(graph, hands[key], h, sink) for key in (a, b)]
            result = signature(graph, sink, depth, edge, *pair)
            dates = exterior_dates(
                states[a],
                states[b],
                graph,
                sink,
                depth,
                edge,
                path(graph, hands[a], h, sink),
                result,
            )
            if dates and result["stop"] != "fork":
                counts["sameExteriorDoorsOrdinalsAndCredits"] += 1
            counts[result["stop"]] += 1
            if result["stop"] == "fork":
                group = "early" if result["prior"] == 0 else "delayed"
                u = result["payer"]
                k, j = result["sides"]
                assert (j - k) % 3 == (
                    states[b][u]["credit"] - states[a][u]["credit"]
                ) % 3
                if sink in result["payees"]:
                    counts["forkHasAbsorber"] += 1
                else:
                    before, after = result["payees"]
                    delta = depth[after] - depth[before]
                    values["fork"].append(delta)
                    if min(depth[before], depth[after]) > edge:
                        values["strictExteriorFork"].append(delta)
                    else:
                        counts["forkReachesBoundary"] += 1
            else:
                group = "noExteriorDifference"
            counts[group] += 1
            if group not in selected:
                selected[group] = h
                checks[str(h)] = dict(**result, sameCommonDates=dates)
            if (
                (a, b) == ("P11", "L0")
                and sink not in first
                and depth[first[0]] != depth[first[1]]
            ):
                # Follow-up custody check: retain every nonzero contribution
                # to the reported amount-at-4 mean, on all three openings.
                selected[f"amountAt4RadialChange{h}"] = h
                checks[str(h)] = dict(**result, sameCommonDates=dates)
        assert counts["fork"] + counts["absorbed"] + counts["entered"] == len(ring)
        assert len(values["first"]) + counts["firstHasAbsorber"] == len(ring)
        assert (
            len(values["second"]) + counts["secondHasAbsorber"]
            == counts["sameIncomingDoor"]
        )
        out["contrasts"][f"{a}-{b}"] = dict(
            counts=dict(sorted(counts.items())),
            **{k: summary(v) for k, v in values.items()},
            selected=selected,
            expected=checks,
        )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opt = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    output = {str(seed): survey(seed) for seed in SEEDS}
    dest = HERE / "ring.json"
    if opt.record:
        dest.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n")
    else:
        assert output == json.loads(dest.read_text())
