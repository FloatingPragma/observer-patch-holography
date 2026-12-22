"""Which matched source is visible using only the new meters at receiver zero?"""

import json
from math import erf, sqrt
import numpy as np
from scipy.sparse.csgraph import dijkstra

from ..signal_clock import detect
from ..signal_clock.packet import EPS
from ..signal_clock.read import geometry
from . import clock, pulse


def front(info, diff):
    pair, graph = geometry(info)
    edges = (pair == 0).any(1)
    distance = (
        dijkstra(graph, directed=False, indices=np.flatnonzero(edges), unweighted=True)
        .min(0)
        .astype(int)
    )
    t, e = np.nonzero(diff)
    if not np.array_equal(e[t == t.min()], [pulse.EDGE]) or t.min() != pulse.WRITE - 1:
        raise ValueError("different launch")
    labels = t + 1 + distance[e]
    earliest = int(labels.min())
    launch = labels == earliest
    # Independent forward propagation with memory. An altered close at a
    # vertex can affect another close there only from the next write.
    ends = np.array(
        [sorted(set(info["faces"][a]) & set(info["faces"][b])) for a, b in pair]
    )
    seen = np.zeros(ends.max() + 1, bool)
    meter = ring = None
    for i, g in enumerate(diff, 1):
        if ring is None and seen[info["faces"][0]].any():
            ring = i
        possible = (g != 0) | seen[ends].any(1)
        if meter is None and any(possible[edges]):
            meter = i
        seen[ends[possible]] = True
    if earliest != meter:
        raise ValueError("different arrival bounds")
    return dict(
        earliest=meter,
        ring=ring,
        launch_alone=int(pulse.WRITE + distance[pulse.EDGE]),
        sources=np.column_stack((t[launch] + 1, e[launch])).tolist(),
    )


def first(d):
    a = np.abs(d.reshape(len(d), -1)).max(1)
    return [int(np.argmax(a > eps) + 1) if (a > eps).any() else None for eps in EPS]


def report():
    items, rows = pulse.read()
    if (
        items["00"]["receipt"]
        != json.loads(pulse.packet.s.HOLD.read_bytes())["cases"][str(pulse.SEED)]
    ):
        raise ValueError("wrong reference")
    for key, item in items.items():
        a, b = pulse.BOOK[key]
        r = item["receipt"]
        left, right = r["seals"]
        if (
            (left["receiver"], right["receiver"]) != (0, 1279)
            or left["active_sha256"] != right["active_sha256"]
            or r["writes"] != len(rows[key]["lo"])
            or item["arm"] != a
            or item["stream"] != (19730210 + a if b else None)
            or item["route"] != items[key[0] + "0"]["route"]
        ):
            raise ValueError("delivery disagreement")
        for col in (
            "order",
            "words",
            "sign",
            "close",
            "source",
            "source_order",
            "source_words",
        ):
            np.testing.assert_array_equal(rows[key][col], rows[key[0] + "0"][col])
    a, b = rows["00"], rows["10"]
    np.testing.assert_array_equal(a["source"], b["source"][::-1])
    np.testing.assert_array_equal(a["source_order"], b["source_order"])
    stop = min(len(a["lo"]), len(b["lo"]))
    changes = {
        k: b[k][:stop].astype(float) - a[k][:stop]
        for k in ("close", "order", "words", "lo", "hi", "rate", "sign", "gain")
    }
    changes["trigger"] = abs(b["sign"][:stop]) - abs(a["sign"][:stop])
    readouts = {k: first(d) for k, d in changes.items() if k != "gain"}
    deadline = min((readouts[k][0] or stop + 1) - 1 for k in ("order", "words"))
    if deadline < 28:
        raise ValueError("unexpected early contact change")
    head, _, _ = clock.read(str(pulse.SEED))
    reach = front(head, changes["gain"])
    for k, field in (("close", "earliest"), ("rate", "ring")):
        t = readouts[k][0]
        if t is not None and (reach[field] is None or t < reach[field]):
            raise ValueError("early field reading")
    # Train on the common-error pair, read two genuinely fresh local meters.
    local = [
        detect.features(rows[k], "")[pulse.WRITE : stop]
        for k in ("00", "10", "01", "11")
    ]

    def score(end):
        data = [x[: end - pulse.WRITE] for x in local]
        measures = detect.score(data[:2], data[2:])
        known = 0.5 * (1 + erf(measures["distance"] / (2 * sqrt(6))))
        return dict(last=end, ideal_equal_prior=known, **measures)

    runs = [score(end) for end in range(pulse.WRITE + 1, stop + 1)]
    resolved = next((r for r in runs if r["resolved"]), None)
    return dict(
        manifest=pulse.s.digest(pulse.ROOT / "manifest.json"),
        stop=stop,
        onset=readouts,
        reach=reach,
        early=score(28),
        before_contacts=score(deadline),
        all_common=score(stop),
        first_both=resolved,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
