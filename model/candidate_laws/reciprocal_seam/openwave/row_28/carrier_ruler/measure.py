"""Blind combinatorial length ruling on complete Reciprocal Seam carrier surveys."""

import argparse
import base64
from collections import Counter, deque
from contextlib import ExitStack
import hashlib
import json
import mmap
from pathlib import Path
import random
import struct

HERE = Path(__file__).resolve().parent
MANIFESTS = {
    "level1": "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
    "level2": "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
    "level3": "3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135",
    "level202-r2582": "51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1",
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
}
NEIGHBORS = {
    "level1": "b7a1ad4779a0b600253d398703626c3da3654f3cbd24b0d8df2d2f70d7b7b808",
    "level3": "f5dc4e3286f8537b4b0b2b5dfb6c5b8cdb7659e88c8e12ad1ecb85daf98feeb7",
    "level2": "26f473c938ff4482be650982c1ab576f79e2aa729691a9df73f52d441c32627a",
}
RECEIVER = 1597151118
DEPTH = 6
RELEASE = "20261203-electric-seams-v1"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def distances(graph, start):
    queue = deque([start])
    hops = {start: 0}
    while queue:
        here = queue.popleft()
        for peer in graph[here]:
            if peer not in hops:
                hops[peer] = hops[here] + 1
                queue.append(peer)
    return hops


def polygons(rows):
    """Trace dual half-edges around primal sites in the supplied rotation system."""
    arcs = {(x, y) for x, peers in rows.items() for y in peers}
    require(
        all(
            len(set(peers)) == len(peers) == 3 and x not in peers
            for x, peers in rows.items()
        ),
        "Malformed owner ports",
    )
    require(
        all(y not in rows or (y, x) in arcs for x, y in arcs),
        "Nonreciprocal surveyed edge",
    )
    unvisited = set(arcs)
    site = {}
    lengths = []
    # Components of a partial successor permutation are paths or closed cycles.
    # A tail can never feed a cycle because each oriented arc has at most one precursor.
    while unvisited:
        start = next(iter(unvisited))
        arc = start
        walk = []
        while arc in unvisited:
            unvisited.remove(arc)
            walk.append(arc)
            x, y = arc
            if y not in rows:
                break
            peer_order = rows[y]
            arc = (y, peer_order[(peer_order.index(x) + 1) % 3])
            if arc == start:
                for edge in walk:
                    site[edge] = len(lengths)
                lengths.append(len(walk))
                break
    return site, lengths


def read_complete(rows):
    require(
        all(y in rows for peers in rows.values() for y in peers),
        "Incomplete owner chart",
    )
    sites, degrees = polygons(rows)
    require(len(sites) == 3 * len(rows), "Open port walks")
    require(
        set(degrees) <= {5, 6} and degrees.count(5) == 12,
        "Carrier valences outside the calibration family",
    )
    primal = {i: set() for i in range(len(degrees))}
    for (x, y), u in sites.items():
        v = sites[y, x]
        require(u != v, "Primitive self-edge")
        primal[u].add(v)
    require(
        all(len(peers) == degrees[i] for i, peers in primal.items()),
        "Duplicate primitive bond",
    )
    require(len(primal) - sum(degrees) // 2 + len(rows) == 2, "Euler check")
    corners = [i for i, d in enumerate(degrees) if d == 5]
    histogram = Counter()
    for i, x in enumerate(corners):
        d = distances(primal, x)
        require(len(d) == len(primal), "Disconnected survey")
        histogram.update(d[y] for y in corners[i + 1 :])
    shortest = min(histogram)
    require(
        shortest & (shortest - 1) == 0 and histogram[shortest] == 30,
        "Noncanonical corner spacing",
    )
    return {
        "owners": len(rows),
        "primal_sites": len(primal),
        "fivefold_sites": len(corners),
        "corner_pair_distances": {str(k): histogram[k] for k in sorted(histogram)},
        "minimum_primitive_edges": shortest,
        "inferred_level_given_family": shortest.bit_length() - 1,
    }


def decode_chart(b64, name):
    raw = base64.b64decode(b64, validate=True)
    require(hashlib.sha256(raw).hexdigest() == NEIGHBORS[name], "Changed full chart")
    return dict(enumerate(struct.iter_unpack("<3I", raw)))


def blind(rows):
    rng = random.Random(873)
    order = list(rows)
    rng.shuffle(order)
    label = {u: 1001 + i * 11 for i, u in enumerate(order)}
    rotated = {}
    for u in order:
        peers = list(rows[u])
        k = rng.randrange(3)
        rotated[label[u]] = tuple(label[x] for x in peers[k:] + peers[:k])
    return rotated


def rooted_signature(rows, start):
    """Encode every port at dual depth ≤ DEPTH, with IDs erased at first contact."""
    identifiers = {start: 0}
    queue = deque([(start, None, 0)])
    signature = []
    while queue:
        here, parent, depth = queue.popleft()
        peers = rows[here]
        first = 0 if parent is None else peers.index(parent)
        labels = []
        for offset in range(3):
            peer = peers[(first + offset) % 3]
            if peer not in identifiers:
                identifiers[peer] = len(identifiers)
                if depth < DEPTH:
                    queue.append((peer, here, depth + 1))
            labels.append(identifiers[peer])
        signature.append(labels)
    return signature


def station_chart(folder, manifest):
    layouts = {"keys.u64": 8, "neighbors.u32": 12, "core-mask.u8": 1}
    total = manifest["owners"]
    with ExitStack() as stack:
        arrays = {}
        for name, width in layouts.items():
            path = folder / "material" / name
            require(
                path.stat().st_size
                == manifest["files"][f"{folder.name}/material/{name}"]["bytes"]
                == width * total,
                "Changed cut extent",
            )
            file = stack.enter_context(path.open("rb"))
            arrays[name] = stack.enter_context(
                mmap.mmap(file.fileno(), 0, access=mmap.ACCESS_READ)
            )

        def key(i):
            return struct.unpack_from("<Q", arrays["keys.u64"], 8 * i)[0]

        lo, hi = 0, total
        while lo < hi:
            mid = (lo + hi) // 2
            if key(mid) < RECEIVER:
                lo = mid + 1
            else:
                hi = mid
        require(lo < total and key(lo) == RECEIVER, "Receiver outside cut")
        queue = deque([(lo, 0)])
        seen = {lo}
        record = []
        while queue:
            i, depth = queue.popleft()
            require(arrays["core-mask.u8"][i] == 1, "Clipped local survey")
            peers = struct.unpack_from("<3I", arrays["neighbors.u32"], 12 * i)
            require(max(peers) < total, "External port")
            record.append([key(i), *(key(k) for k in peers)])
            if depth < DEPTH:
                for k in peers:
                    if k not in seen:
                        seen.add(k)
                        queue.append((k, depth + 1))
    return sorted(record)


def acquire(archive):
    samples = {"complete": {}, "large_cuts": {}, "local_charts": {}}
    for name, digest in MANIFESTS.items():
        folder = archive / name
        raw = (folder / "manifest.json").read_bytes()
        require(hashlib.sha256(raw).hexdigest() == digest, "Different run manifest")
        m = json.loads(raw)
        require(m["release"] == RELEASE and m["run"] == name, "Wrong release")
        if name in NEIGHBORS:
            require(
                m["closure_certified"] and m["reporting_owners"] == m["owners"],
                "Cut sphere",
            )
            data = (folder / "material/neighbors.u32").read_bytes()
            require(
                hashlib.sha256(data).hexdigest()
                == NEIGHBORS[name]
                == m["files"][f"{name}/material/neighbors.u32"]["sha256"],
                "Different native ports",
            )
            samples["complete"][name] = base64.b64encode(data).decode()
        else:
            chart = station_chart(folder, m)
            key = hashlib.sha256(
                json.dumps(chart, separators=(",", ":")).encode()
            ).hexdigest()
            samples["local_charts"][key] = chart
            samples["large_cuts"][name] = {
                "chart_sha256": key,
                "owners_including_buffer": m["owners"],
                "reporting_owners": m["reporting_owners"],
            }
    return samples


def evaluate(sample):
    complete = {}
    for name, b64 in sample["complete"].items():
        raw = decode_chart(b64, name)
        rows = blind(raw)
        decoded = read_complete(rows)
        require(decoded == read_complete(raw), "Address or port-zero dependence")
        require(all(len(peers) == 3 for peers in rows.values()), "Owner graph changed")
        complete[name] = decoded
    require(
        [
            complete[n]["inferred_level_given_family"]
            for n in ("level1", "level2", "level3")
        ]
        == [1, 2, 3],
        "Blinded calibration misses archive labels",
    )
    local = {}
    for key, survey in sample["local_charts"].items():
        require(
            hashlib.sha256(
                json.dumps(survey, separators=(",", ":")).encode()
            ).hexdigest()
            == key,
            "Changed local rows",
        )
        rows = {x: peers for x, *peers in survey}
        require(RECEIVER in rows, "Missing central receiver")
        inside = {x: [y for y in peers if y in rows] for x, peers in rows.items()}
        depth = distances(inside, RECEIVER)
        require(
            len(depth) == len(rows) and max(depth.values()) == DEPTH,
            "Local ball changed",
        )
        signature = rooted_signature(rows, RECEIVER)
        small = decode_chart(sample["complete"]["level3"], "level3")
        require(
            signature == rooted_signature(small, 4),
            "The held Level 3 crop can be distinguished by its ports",
        )
        _, vals = polygons(rows)
        try:
            read_complete(rows)
        except ValueError as exc:
            require(str(exc) == "Incomplete owner chart", "Unexpected failure on crop")
        else:
            raise AssertionError("Accepted clipped chart")
        local[key] = {
            "sampled_owners": len(rows),
            "depth_in_dual_hops": DEPTH,
            "fully_circled_site_valences": {
                str(k): v for k, v in sorted(Counter(vals).items())
            },
            "complete_reader": "incomplete chart",
            "identical_rooted_rotation_chart": {
                "archive": "level3",
                "owner": 4,
                "radius": DEPTH,
                "includes_fringe_names": True,
            },
        }
    require(
        set(sample["large_cuts"]) == MANIFESTS.keys() - NEIGHBORS.keys(),
        "Missing slice",
    )
    bounds = {}
    for n, m in sample["large_cuts"].items():
        require(m["chart_sha256"] in local, "Missing station survey")
        # This even grants each carrier triangle three distinct vertices.
        bound = 3 * m["owners_including_buffer"]
        require(bound < 2**202, "Size bound fails")
        bounds[n] = {
            "owners_including_buffer": m["owners_including_buffer"],
            "maximum_distinct_primal_vertices_witnessed": bound,
            "local_chart_sha256": m["chart_sha256"],
        }
    return {
        "release": RELEASE,
        "manifest_sha256": MANIFESTS,
        "calibration": complete,
        "central_receiver": RECEIVER,
        "local_chart_results": local,
        "cut_bounds": bounds,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--archive",
        type=Path,
        help="reacquire the three complete and three central charts",
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="replace fixtures after archive acquisition",
    )
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires --archive")
    chartfile = HERE / "charts.json"
    outfile = HERE / "readings.json"
    if args.archive:
        charts = acquire(args.archive)
    else:
        charts = json.loads(chartfile.read_text())
    result = evaluate(charts)
    if args.write:
        chartfile.write_text(
            json.dumps(charts, sort_keys=True, separators=(",", ":")) + "\n"
        )
        outfile.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    else:
        require(
            charts == json.loads(chartfile.read_text())
            and result == json.loads(outfile.read_text()),
            "Different acquisition or inference",
        )
    print("Reconstructed three primitive rulers and checked the three cut bounds.")


if __name__ == "__main__":
    main()
