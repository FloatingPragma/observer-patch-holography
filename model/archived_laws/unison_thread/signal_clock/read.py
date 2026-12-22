"""Onset of the measured signals and the reply detector on the agreed copies."""

import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from ..field_front.read import first
from . import detect, packet, return_packet, reply
from .run import BASE, CASES, HERE, s

TEST = HERE / "return_meter"


def earliest(a):
    return int(np.min(a[a > 0])) if np.any(a > 0) else None


def geometry(info):
    mesh = packet.response.reader.layout(info)
    edge, corner = [], []
    for centres, ids, _ in mesh.rings:
        edge.extend(ids.ravel())
        corner.extend(np.repeat(centres, ids.shape[1]))
    incidence = csr_matrix(
        (np.ones(len(edge)), (edge, corner)), shape=(len(mesh.pair), mesh.corners)
    )
    np.testing.assert_array_equal(incidence.sum(1).A1, 2)
    return mesh.pair, incidence @ incidence.T


def front(trial, edges, graph, write):
    starts = packet.first(trial["diff"] != 0)
    idx = np.flatnonzero(starts)
    actual = trial["front"]
    if not len(idx):
        if np.any(actual):
            raise ValueError("field in blank")
        return None
    if starts[idx].min() != write:
        raise ValueError("first source")
    dist = dijkstra(graph, directed=False, indices=idx, unweighted=True).astype(int)
    reach = np.min(starts[idx, None] + dist, axis=0)
    if np.any((actual != 0) & (actual < reach)):
        raise ValueError("response too early")
    site = reach[edges].min()
    src = idx[starts[idx] + dist[:, edges].min(axis=1) == site]
    observed = actual[0]
    return dict(
        source_edges=idx[starts[idx] == write].tolist(),
        earliest=int(site),
        ties=src.tolist(),
        source_labels=starts[src].tolist(),
        min_launch=int(write + dist[starts[idx] == write][:, edges].min()),
        exact=int((observed == reach).sum()),
        unseen=int((observed == 0).sum()),
        seen=[earliest(z[edges]) for z in actual],
    )


def onset(ref, trial, name, write, eligible):
    n = len(trial["diff"])
    kinds = ["lo", "hi", "close", "rate", "lab", "word", "hand"]

    def delta(k):
        return trial[name + k][:n].astype(float) - ref[name + k][:n]

    changes = {k: delta(k) for k in kinds}
    changes["trigger"] = abs(trial[name + "hand"][:n]) - abs(ref[name + "hand"][:n])
    changes["gain"] = trial["diff"][:, eligible]
    changes["opening"] = np.column_stack([changes[k] for k in ("lo", "hi")])
    result = {}
    for k, d in changes.items():
        times = [first(d, eps) for eps in packet.EPS]
        if k in ("lo", "hi", "close", "rate", "opening"):
            row = dict(labels=times)
            at = times[0]
            if at is not None:
                row.update(
                    first_peak=float(abs(d[at - 1]).max()),
                    first_norm_in_errors=float(
                        np.linalg.norm(d[at - 1])
                        / np.sqrt(6 if k in ("lo", "hi", "opening") else 3)
                    ),
                )
            result[k] = row
        else:
            result[k] = times[0]
    return result


def station(ref, trial, write, h, peer, deadline, graph, pair):
    home = 1279 - h
    local, target = ("b", "a") if h else ("a", "b")
    (e,) = np.flatnonzero((pair == sorted((h, peer))).all(1))
    ix = np.flatnonzero((pair == h).any(1)).tolist().index(e)
    a = ref[local + "lo"][write - 1, ix]
    b = ref[local + "hi"][write - 1, ix]
    if (
        a == b
        or a != trial[local + "hi"][write - 1, ix]
        or b != trial[local + "lo"][write - 1, ix]
    ):
        raise ValueError("no launch")
    edges = np.any(pair == home, axis=1)
    report = onset(ref, trial, target, write, edges)
    bound = front(trial, edges, graph, write)
    if bound is not None and bound["seen"] != report["close"]["labels"]:
        raise ValueError("wrong receiver front")
    n = len(trial["diff"])
    (slot,) = np.flatnonzero(ref[local + "lab"][write - 1] == peer)
    w = ref[local + "word"][write - 1, slot]
    return dict(
        write=write,
        receiver=home,
        deadline=deadline,
        common=n,
        word=int(w),
        seam=int(e),
        changed_local_opening=float(b - a),
        station=report,
        front=bound,
        changed_homes=(trial["changed"] > 0).sum(1).tolist(),
    )


def scores(ref, after, manifest=TEST / "manifest.json"):
    meta = json.loads(manifest.read_bytes())
    if any(meta[k] != v for k, v in reply.plan().items() if k != "numpy") or meta[
        "arms"
    ] != s.digest(return_packet.VIEW / "manifest.json"):
        raise ValueError("wrong trial")
    tests = []
    for i, train in enumerate((ref, after)):
        k = f"reply-{i}"
        record = meta["cases"][k]
        path = manifest.parent / (k + ".npz")
        seals = record["seals"]
        if (
            record["stream"] != 1671740 + i
            or record["write"] != 174
            or record["training"] != BASE + ("-reply" if i else "")
            or record["file"] != s.digest(path)
            or [r["receiver"] for r in seals] != [0, 1279]
            or seals[0]["active_sha256"] != seals[1]["active_sha256"]
            or record["writes"] != len(train["blo"])
        ):
            raise ValueError("unverified return")
        with np.load(path) as a:
            tests.append(dict(a))
    templates = [detect.features(z, "b")[174:] for z in (ref, after)]
    n = min(map(len, templates)) + 174
    contact = np.flatnonzero(
        (ref["blab"][:n] != after["blab"][:n]).any(1)
        | (ref["bword"][:n] != after["bword"][:n]).any(1)
    )
    stop = int(contact[0]) if len(contact) else n
    ends = {str(t): t for t in [198, 238, 302, 430] if t <= n} | dict(
        final=n, before_contacts=stop
    )
    report = {}
    for name, t in ends.items():
        if t < 174:
            raise ValueError("premature change")
        m = t - 174

        def compare(prefix):
            return detect.score(
                [v[:m] for v in templates],
                [detect.features(z, prefix)[:m] for z in tests],
            )

        report[name] = dict(
            last=t, **compare("b"), other_receiver=compare("a").get("scores")
        )
    return report


def read():
    data, _ = packet.load()
    extra, _ = return_packet.load()
    info, _ = packet.baseline.load()
    pair, graph = geometry(info)
    out = dict(
        view=s.digest(packet.VIEW / "hashes.json"),
        reply=s.digest(return_packet.VIEW / "hashes.json"),
        test=s.digest(TEST / "manifest.json"),
        eps=list(packet.EPS),
    )
    for k, args in CASES.items():
        out[k] = station(data["base"], data[k], *args, graph, pair)
    for name, key in (("reply", "base"), ("blank", "b109")):
        out[name] = station(data[key], extra[name], 174, 0, 256, None, graph, pair)
    out["scores"] = scores(data["base"], extra["reply"])
    return out


if __name__ == "__main__":
    print(json.dumps(read(), indent=1))
