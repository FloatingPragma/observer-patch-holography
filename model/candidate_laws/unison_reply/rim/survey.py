"""Distinguish active measurements, imports, and the two branches of a single read."""

from hashlib import sha256
import json
from math import log, log1p

import numpy as np

from .. import forecast, front, packet, readout, records
from ..crossing import predict, reserve
from . import branch


def versions(arm, receipt):
    """Reconstruct the original chain of prefix commitments up to the last active write."""
    info, t, h = arm
    flags = info["stop_flags"]
    w = front._words(info).astype(np.uint8)
    v = records.versions.Versions(info, flags[0], h)
    with records.versions.active_reads(records.trigger):
        for a, row in enumerate(w):
            v.repair(
                row,
                *(t[k][a] for k in ("lo", "hi", "rate", "close")),
                flags[a + 1],
                t["lab"][a],
            )
    if sha256(v.root.tobytes()).hexdigest() != receipt["seals"][0]["active_sha256"]:
        raise ValueError("changed active commitment")
    return np.stack(v.snapshots)


def probability(arm):
    """Forecast the local detector from the incoming path, ignoring its answer."""
    i, t, h = arm
    if (
        h[1, 11] != -1
        or t["lab"][2, 11, 0] != 12
        or t["lab"][2, 12].tolist() != [11, 17, 13]
    ):
        raise ValueError("changed crossing")
    w = front._words(i)
    if w[2, 12].tolist() != [12, 40, 40] or w[2, 11, 0] != 28:
        raise ValueError("missing transfer")
    angles = (
        (t["lo"][2, predict.EDGES] - t["hi"][2, predict.EDGES]) / np.sqrt(12) / np.pi
    )
    row = predict.row_vector(predict.inputs(i, t), angles, False)
    return predict.compare(row)["native"]


def entropy(p):
    return -p * log(p) - (1 - p) * log1p(-p)


def slopes(p, q):
    # Pr(Z=1)=1/2+t, calibrated conditional Pr(plus|Z)=p,q.
    m = (p + q) / 2
    return dict(
        plus=[p, q],
        conditional=[entropy(p), entropy(q)],
        full_slope=entropy(q) - entropy(p),
        sign_only_slope=(q - p) * log((1 - m) / m),
        setting_only_slope=0.0,
        original_slope=log(3),
    )


def history(arm, site, end):
    return json.dumps(readout.project(arm, site, end), sort_keys=True)


def group(prefix, data, cases):
    keys = [prefix + z + u for z in "01" for u in "lh"]
    versions15 = []
    durations = set()
    offset = set()
    per_site = [set() for _ in range(20)]
    seen = []
    for key in keys:
        arm = data[key]
        i, t, h = arm
        offset.add(sum(np.count_nonzero(r) for r in h[:2]) + branch.address(h)[1])
        durations.add(len(h))
        versions15.append(versions(arm, cases[key])[:, 15])
        pr = probability(arm)
        if (branch.VALUES[key[-1]] < pr) != (h[2, 12] == 1):
            raise ValueError("wrong predicted sign")
        seen.append(pr)
        for site, rows in enumerate(per_site):
            rows.add(history(arm, site, len(h)))
    if len(durations) != 1 or len(offset) != 1 or seen[::2] != seen[1::2]:
        raise ValueError("unmatched end, draw or preparation")
    joint = [len({bytes(v) for v in row}) for row in zip(*versions15)]
    i, t, h = data[keys[0]]
    loads = front._words(i)[2, :, -1] // 3 % 3
    return dict(
        writes=durations.pop(),
        uniform=int(offset.pop()),
        active_alternatives={
            str(s): len(x) for s, x in enumerate(per_site) if len(x) > 1
        },
        neighbors12={str(s): int(loads[s]) for s in i["neighbors"][12]},
        prefix_counts15=joint,
        first_import_difference15=next(
            (j for j, n in enumerate(joint) if n != 1), None
        ),
        plus=seen[::2],
    )


def ordinary():
    """One sign at a time. Keep every other report, edge and tie rule fixed."""
    out = {}
    for seed, pair in reserve.load():
        arm = pair["reply"]
        i, t, h = arm
        records.verify(*arm)
        # A close at natural consent has no following active order.
        same = zero = total = 0
        peers = np.array(i["partners"])
        index = forecast.edges(i)
        edge = np.array(
            [
                [index[tuple(sorted((s, int(p))))] for p in row]
                for s, row in enumerate(peers)
            ]
        )
        orient = np.where(np.arange(len(peers))[:, None] < peers, 1, -1)
        if len(h):
            w = front._words(i)
        for a, s in zip(*np.nonzero(h[:-1])):
            loads = w[a, :, -1] // 3 % 3
            delta = loads[:, None] - loads[peers]

            def rank(sign):
                penalty = (1 + sign[:, None] + sign[peers]) / 2
                score = delta * orient * t["close"][a, edge] - abs(delta) * penalty
                return np.take_along_axis(
                    peers, np.argsort(-score, kind="stable"), axis=1
                )

            before = h[a].copy()
            if not np.array_equal(rank(before), t["lab"][a + 1]):
                raise ValueError("wrong reference order")
            before[s] *= -1
            equal = bool(np.all(loads[peers[s]] == 1))
            silent = np.array_equal(rank(before), t["lab"][a + 1])
            if equal and not silent:
                raise ValueError("a zero edge carried a price")
            total += 1
            same += int(silent)
            zero += int(equal)
        out[seed] = dict(
            reads=total,
            all_single=zero,
            unchanged=same,
            changes=total - same,
            final=int(np.count_nonzero(h[-1:])),
        )
    return out


def report():
    data = branch.load()
    cases = json.loads(branch.BOOK.read_bytes())["cases"]
    groups = {k: group(k, data, cases) for k in sorted({name[:3] for name in data})}
    p, q = groups["a10"]["plus"]
    if any(
        not np.allclose(v["plus"], [p, q], atol=1.0e-12, rtol=0)
        for v in groups.values()
    ):
        raise ValueError("calibration changed")
    return dict(
        receipt=packet.digest(branch.BOOK),
        groups=groups,
        entropy=slopes(p, q),
        ordinary=ordinary(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
